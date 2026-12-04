// SPDX-License-Identifier: GPL-3.0-or-later
// FFD-inspired residual preconditioning; physical equations stay in their caller.
// The segregated vector solve sequence is adapted from OpenFOAM fvMatrixSolve.C:
// Copyright (C) 2011-2016 OpenFOAM Foundation; 2016-2023 OpenCFD Ltd.
#ifndef ffdMacroIteration_H
#define ffdMacroIteration_H

#include "fvCFD.H"
#include "interpolationCellPoint.H"
#include <algorithm>
#include <cmath>
#include <vector>

namespace Foam
{

class ffdCharacteristicResponse
{
    const fvMesh& mesh_;
    bool polyhedral_;
    mutable pointField departurePoints_;
    mutable labelList departureCells_;
    Vector<label> n_;
    vector lo_, dx_;
    labelList cells_;
    FixedList<bool,3> periodic_;
    FixedList<scalarField,3> centres_,edges_;
    vectorField cellWidths_;
    bool uniform_=true;
    labelList flatIndices_;
    FixedList<labelList,3> lineMinusCells_,linePlusCells_;
    List<direction> faceAxes_;

    struct rayCoefficients
    {
        label step;
        scalar halfWeight, fullWeight, halfDecay, fullDecay, divisor;
    };
    mutable FixedList<List<rayCoefficients>,3> rays_;
    mutable List<FixedList<label,8>> interpolationCells_;
    mutable List<FixedList<scalar,8>> interpolationWeights_;

    label stride(direction a) const
    {
        return a==0 ? 1 : (a==1 ? n_.x() : n_.x()*n_.y());
    }

public:
    explicit ffdCharacteristicResponse(const fvMesh& mesh, const bool polyhedral=false)
    : mesh_(mesh), polyhedral_(polyhedral), cells_(mesh.nCells(),-1), periodic_(false)
    {
        if (Pstream::parRun())
            FatalErrorInFunction << "FFD characteristic response currently requires serial execution"
                << exit(FatalError);
        if (polyhedral_)
        {
            n_=Vector<label>(Zero);
            forAll(mesh.boundary(),patchi)
                if (mesh.boundary()[patchi].coupled())
                    FatalErrorInFunction << "Polyhedral FFD backtrace requires uncoupled boundary patches"
                        << exit(FatalError);
            return;
        }
        const boundBox box(mesh.points(),false);
        lo_=box.min();
        for (direction a=0; a<3; ++a)
        {
            std::vector<scalar> coordinates;
            forAll(mesh.C(),c) coordinates.push_back(mesh.C()[c][a]);
            std::sort(coordinates.begin(),coordinates.end());
            const scalar tol=1e-8*(box.max()[a]-lo_[a]);
            DynamicList<scalar> unique;
            scalar last=coordinates.front();unique.append(last);
            for (scalar x:coordinates)
                if (x-last>tol) { unique.append(x); last=x; }
            centres_[a]=unique;n_[a]=unique.size();
            dx_[a]=(box.max()[a]-lo_[a])/n_[a];
            coordinates.clear();
            forAll(mesh.points(),p) coordinates.push_back(mesh.points()[p][a]);
            std::sort(coordinates.begin(),coordinates.end());
            unique.clear();last=coordinates.front();unique.append(last);
            for (scalar x:coordinates)
                if (x-last>tol) { unique.append(x);last=x; }
            edges_[a]=unique;
            if (edges_[a].size()!=n_[a]+1)
                FatalErrorInFunction << "FFD requires tensor Cartesian coordinate planes" << exit(FatalError);
            forAll(centres_[a],i)
            {
                if (mag(centres_[a][i]-.5*(edges_[a][i]+edges_[a][i+1]))>tol)
                    FatalErrorInFunction << "FFD requires Cartesian cell centres" << exit(FatalError);
                if (mag((edges_[a][i+1]-edges_[a][i])/dx_[a]-1)>1e-7) uniform_=false;
            }
        }
        if (n_.x()*n_.y()*n_.z()!=mesh.nCells())
            FatalErrorInFunction << "FFD requires a tensor Cartesian cell grid" << exit(FatalError);
        cellWidths_.setSize(mesh.nCells());
        forAll(mesh.C(),c)
        {
            Vector<label> ijk;
            for (direction a=0; a<3; ++a)
            {
                const auto at=std::lower_bound(centres_[a].begin(),centres_[a].end(),
                    mesh.C()[c][a]-1e-9*dx_[a]);
                ijk[a]=label(at-centres_[a].begin());
                if (ijk[a]>=n_[a] || mag(*at-mesh.C()[c][a])>1e-7*dx_[a])
                    FatalErrorInFunction << "FFD requires tensor Cartesian cell centres"
                        << exit(FatalError);
                cellWidths_[c][a]=edges_[a][ijk[a]+1]-edges_[a][ijk[a]];
            }
            const label flat=ijk.x()+n_.x()*(ijk.y()+n_.y()*ijk.z());
            const scalar volume=cellWidths_[c].x()*cellWidths_[c].y()*cellWidths_[c].z();
            if (cells_[flat]>=0 || mag(mesh.V()[c]/volume-1)>1e-7)
                FatalErrorInFunction << "FFD Cartesian volume/addressing mismatch" << exit(FatalError);
            cells_[flat]=c;
        }
        forAll(mesh.Sf(),facei)
        {
            const vector normal=mesh.Sf()[facei]/mag(mesh.Sf()[facei]);
            if (max(mag(normal.x()),max(mag(normal.y()),mag(normal.z())))<1-1e-8)
                FatalErrorInFunction << "FFD requires axis-aligned Cartesian faces" << exit(FatalError);
        }
        FixedList<label,6> totalFaces(0), cyclicFaces(0);
        forAll(mesh.boundary(),patchi)
        {
            const fvPatch& patch=mesh.boundary()[patchi];
            if (patch.coupled() && patch.type()!="cyclic")
                FatalErrorInFunction << "FFD supports translational cyclic patches only"
                    << exit(FatalError);
            forAll(patch,pf)
            {
                const vector sf=patch.Sf()[pf];
                direction a=0;
                for (direction b=1; b<3; ++b) if (mag(sf[b])>mag(sf[a])) a=b;
                const label end=2*a+(sf[a]>0 ? 1:0);
                ++totalFaces[end];
                if (patch.type()=="cyclic") ++cyclicFaces[end];
            }
        }
        for (direction a=0; a<3; ++a)
        {
            if (mesh_.solutionD()[a]>=0) rays_[a].setSize(mesh.nCells());
            if (cyclicFaces[2*a] || cyclicFaces[2*a+1])
            {
                if (cyclicFaces[2*a]!=totalFaces[2*a]
                 || cyclicFaces[2*a+1]!=totalFaces[2*a+1])
                    FatalErrorInFunction << "FFD needs complete opposing cyclic planes"
                        << exit(FatalError);
                periodic_[a]=true;
            }
        }
        flatIndices_.setSize(mesh.nCells());
        forAll(cells_,flat) flatIndices_[cells_[flat]]=flat;
        faceAxes_.setSize(mesh.nInternalFaces());
        forAll(faceAxes_,f)
        {
            direction a=0;
            for (direction b=1;b<3;++b) if (mag(mesh.Sf()[f][b])>mag(mesh.Sf()[f][a])) a=b;
            faceAxes_[f]=a;
        }
        for (direction a=0;a<3;++a)
        {
            lineMinusCells_[a].setSize(mesh.nCells(),-1);
            linePlusCells_[a].setSize(mesh.nCells(),-1);
            if (mesh.solutionD()[a]<0) continue;
            const label jump=stride(a),length=n_[a];
            forAll(cells_,flat)
            {
                const label c=cells_[flat],i=(flat/jump)%length;
                if (i>0) lineMinusCells_[a][c]=cells_[flat-jump];
                else if (periodic_[a]) lineMinusCells_[a][c]=cells_[flat+(length-1)*jump];
                if (i+1<length) linePlusCells_[a][c]=cells_[flat+jump];
                else if (periodic_[a]) linePlusCells_[a][c]=cells_[flat-(length-1)*jump];
            }
        }
    }

    const Vector<label>& shape() const { return n_; }
    bool polyhedral() const { return polyhedral_; }
    const labelList& addressing() const { return cells_; }
    bool periodic(const direction axis) const { return periodic_[axis]; }
    const labelList& flatIndices() const { return flatIndices_; }
    const List<direction>& faceAxes() const { return faceAxes_; }
    const FixedList<labelList,3>& minusCells() const { return lineMinusCells_; }
    const FixedList<labelList,3>& plusCells() const { return linePlusCells_; }

    scalar maxCo(const volVectorField& velocity, const scalar dt) const
    {
        if (polyhedral_)
        {
            const surfaceScalarField flux(mag(fvc::flux(velocity)));
            return 0.5*dt*gMax(fvc::surfaceSum(flux)().primitiveField()/mesh_.V());
        }
        scalar co=0;
        forAll(velocity,c)
            for (direction a=0; a<3; ++a)
                if (mesh_.solutionD()[a]>=0)
                    co=max(co,mag(velocity[c][a])*dt/(uniform_ ? dx_[a]:cellWidths_[c][a]));
        return co;
    }

    // Refresh once per frozen-velocity solve; reuse storage, never stale values.
    void prepare(const volVectorField& velocity,const scalar dt) const
    {
        if (!uniform_)
            FatalErrorInFunction << "Stretched Cartesian FFD uses transport semiLagrangian"
                << exit(FatalError);
        for (direction a=0; a<3; ++a)
        {
            if (mesh_.solutionD()[a]<0) continue;
            forAll(velocity,c)
            {
                rayCoefficients& ray=rays_[a][c];
                const scalar speed=velocity[c][a];
                ray.step=mag(speed)<VSMALL ? 0 : (speed>0 ? -1:1);
                if (!ray.step) continue;
                const scalar h=dx_[a]/(mag(speed)*dt);
                ray.halfWeight=-std::expm1(-0.5*h);
                ray.fullWeight=-std::expm1(-h);
                ray.halfDecay=std::exp(-0.5*h);
                ray.fullDecay=std::exp(-h);
                ray.divisor=periodic_[a] ? -std::expm1(-n_[a]*h):1;
            }
        }
    }

    template<class Type>
    void applyPrepared
    (
        const Field<Type>& source,
        Field<Type>& result,
        Field<Type>& input
    ) const
    {
        result=source;
        for (direction a=0; a<3; ++a)
        {
            if (mesh_.solutionD()[a]<0) continue;
            input=result;
            const label jump=stride(a), count=n_[a];
            forAll(cells_,flat)
            {
                const label c=cells_[flat], i=(flat/jump)%count;
                const rayCoefficients& ray=rays_[a][c];
                if (!ray.step) continue;
                scalar remaining=1;
                Type value=pTraits<Type>::zero;
                label donor=i;
                // Integral along x-u*t with exp(-t/dt)/dt weighting.
                // A single cyclic circuit has an exact geometric-series tail.
                for (label segment=0; segment<=count; ++segment)
                {
                    if (!periodic_[a] && (donor<0 || donor>=count)) break;
                    const bool half=segment==0 || (periodic_[a] && segment==count);
                    const scalar weight=remaining*(half ? ray.halfWeight:ray.fullWeight);
                    const label wrapped=periodic_[a] ? (donor%count+count)%count:donor;
                    value+=weight*input[cells_[flat+(wrapped-i)*jump]];
                    remaining*=half ? ray.halfDecay:ray.fullDecay;
                    if (remaining<VSMALL) break;
                    donor+=ray.step;
                }
                if (periodic_[a]) value/=ray.divisor;
                result[c]=value;
            }
        }
    }

    template<class Type>
    Field<Type> apply(const Field<Type>& source,const volVectorField& velocity,const scalar dt) const
    {
        prepare(velocity,dt);
        Field<Type> result(source.size()),input(source.size());
        applyPrepared(source,result,input);
        return result;
    }

    // Single frozen-velocity backtrace, with a homogeneous incoming increment.
    void prepareSemiLagrangian(const volVectorField& velocity,const scalar dt) const
    {
        if (polyhedral_)
        {
            departurePoints_.setSize(mesh_.nCells());
            departureCells_.setSize(mesh_.nCells());
            forAll(velocity,c)
            {
                departurePoints_[c]=mesh_.C()[c]-dt*velocity[c];
                departureCells_[c]=mesh_.findCell(departurePoints_[c]);
            }
            return;
        }
        interpolationCells_.setSize(mesh_.nCells());
        interpolationWeights_.setSize(mesh_.nCells());
        forAll(velocity,c)
        {
            Vector<label> lower(Zero);
            vector fraction(Zero);
            label active=0;
            for (direction a=0;a<3;++a)
            {
                if (mesh_.solutionD()[a]<0) continue;
                active|=label(1)<<a;
                if (uniform_)
                {
                    const scalar departure=(mesh_.C()[c][a]-lo_[a])/dx_[a]-0.5
                        -velocity[c][a]*dt/dx_[a];
                    lower[a]=label(std::floor(departure));
                    fraction[a]=departure-lower[a];
                }
                else
                {
                    const scalarField& coordinates=centres_[a];
                    const scalar length=edges_[a].last()-lo_[a];
                    scalar departure=mesh_.C()[c][a]-velocity[c][a]*dt;
                    if (periodic_[a]) departure=lo_[a]+departure-lo_[a]
                        -std::floor((departure-lo_[a])/length)*length;
                    const scalar left=periodic_[a] ? coordinates.last()-length
                        : 2*lo_[a]-coordinates.first();
                    const scalar right=periodic_[a] ? coordinates.first()+length
                        : 2*edges_[a].last()-coordinates.last();
                    if (departure<left) { lower[a]=-2;fraction[a]=0; }
                    else if (departure>right) { lower[a]=n_[a];fraction[a]=0; }
                    else
                    {
                        lower[a]=label(std::upper_bound(coordinates.begin(),coordinates.end(),departure)
                            -coordinates.begin())-1;
                        const scalar x0=lower[a]<0 ? left:coordinates[lower[a]];
                        const scalar x1=lower[a]+1>=n_[a] ? right:coordinates[lower[a]+1];
                        fraction[a]=(departure-x0)/(x1-x0);
                    }
                }
            }
            for (label corner=0;corner<8;++corner)
            {
                scalar weight=1;
                Vector<label> donor(lower);
                bool valid=!(corner & ~active);
                for (direction a=0;a<3 && valid;++a)
                {
                    if (!(active & (label(1)<<a))) continue;
                    const bool high=corner & (label(1)<<a);
                    donor[a]+=high;
                    weight*=high ? fraction[a] : 1-fraction[a];
                    if (periodic_[a]) donor[a]=(donor[a]%n_[a]+n_[a])%n_[a];
                    else if (donor[a]<0 || donor[a]>=n_[a]) valid=false;
                }
                interpolationCells_[c][corner]=valid
                    ? cells_[donor.x()+n_.x()*(donor.y()+n_.y()*donor.z())] : -1;
                interpolationWeights_[c][corner]=valid ? weight : 0;
            }
        }
    }

    template<class Type>
    void applySemiLagrangian(const Field<Type>& source,Field<Type>& result) const
    {
        result.setSize(source.size());
        if (polyhedral_)
        {
            wordList patchTypes(mesh_.boundary().size(),"fixedValue");
            forAll(patchTypes,p)
                if (mesh_.boundary()[p].type()=="empty") patchTypes[p]="empty";
            GeometricField<Type,fvPatchField,volMesh> residualField
            (
                IOobject("ffdBacktraceSource",mesh_.time().timeName(),mesh_,
                    IOobject::NO_READ,IOobject::NO_WRITE,false),mesh_,
                dimensioned<Type>("zero",dimless,pTraits<Type>::zero),patchTypes
            );
            residualField.primitiveFieldRef()=source;
            residualField.correctBoundaryConditions();
            // A residual changes on every response. Never register/cache its
            // point interpolation (scalar and vector responses share this path).
            const auto pointValues=volPointInterpolation::New(mesh_).interpolate
            (
                residualField,"ffdBacktracePoints",false
            );
            forAll(source,c)
            {
                result[c]=pTraits<Type>::zero;
                if (departureCells_[c]<0) continue;
                const cellPointWeight cpw(mesh_,departurePoints_[c],departureCells_[c]);
                result[c]=source[cpw.cell()]*cpw.weights()[0];
                for (label j=0;j<3;++j)
                    result[c]+=pointValues()[cpw.faceVertices()[j]]*cpw.weights()[j+1];
            }
            return;
        }
        forAll(source,c)
        {
            Type value=pTraits<Type>::zero;
            for (label corner=0;corner<8;++corner)
            {
                const label donor=interpolationCells_[c][corner];
                if (donor>=0) value+=interpolationWeights_[c][corner]*source[donor];
            }
            result[c]=value;
        }
    }
};

template<class Type>
class ffdCorrectionMatrix : public fvMatrix<Type>
{
public:
    using fvMatrix<Type>::addBoundaryDiag;
    using fvMatrix<Type>::addBoundarySource;
    explicit ffdCorrectionMatrix(const tmp<fvMatrix<Type>>& matrix) : fvMatrix<Type>(matrix) {}
    explicit ffdCorrectionMatrix(const fvMatrix<Type>& matrix) : fvMatrix<Type>(matrix) {}
};

// Fixed-budget directional line relaxation of the assembled diffusion matrix.
// Each line is tridiagonal; a cyclic line adds an exact rank-one correction.
// Boundary coefficients and prescribed rows come from fvMatrix unchanged.
template<class Type>
void solveFFDLines
(
    ffdCorrectionMatrix<Type>& matrix,
    const ffdCharacteristicResponse& grid,
    const label scans
)
{
    const fvMesh& mesh=matrix.psi().mesh();
    const auto& cells=grid.addressing();
    const auto shape=grid.shape();
    const FixedList<label,3> strides{1,shape.x(),shape.x()*shape.y()};
    const label count=mesh.nCells();
    const auto& flatIndex=grid.flatIndices();
    const auto& minusCell=grid.minusCells();const auto& plusCell=grid.plusCells();
    const auto& owner=mesh.owner();const auto& neighbour=mesh.neighbour();
    const auto valid=mesh.template validComponents<Type>();
    Field<Type> source(matrix.source());matrix.addBoundarySource(source,false);
    scalarField diagonal(count),values(count),rhs(count);
    FixedList<scalarField,3> lower,upper;
    const label width=max(shape.x(),max(shape.y(),shape.z()));
    scalarField lineD(width),lineR(width),lineL(width),lineU(width),factor(width),z(width);
    labelList lineCells(width);
    for (direction a=0;a<3;++a)
    { lower[a].setSize(count);lower[a]=0;upper[a].setSize(count);upper[a]=0; }
    forAll(neighbour,f)
    {
        const direction a=grid.faceAxes()[f];
        const label c=owner[f],j=neighbour[f];
        if (flatIndex[j]>flatIndex[c])
        { upper[a][c]=matrix.upper()[f];lower[a][j]=matrix.lower()[f]; }
        else
        { lower[a][c]=matrix.upper()[f];upper[a][j]=matrix.lower()[f]; }
    }
    for (direction component=0;component<pTraits<Type>::nComponents;++component)
    {
        if (Foam::component(valid,component)<0) continue;
        diagonal=matrix.diag();matrix.addBoundaryDiag(diagonal,component);
        values=matrix.psi().primitiveField().component(component);
        rhs=source.component(component);
        forAll(mesh.boundary(),p)
        {
            const fvPatch& patch=mesh.boundary()[p];
            if (!patch.coupled()) continue;
            const scalarField patchCoefficients(matrix.boundaryCoeffs()[p].component(component));
            forAll(patch,f)
            {
                direction a=0;
                for (direction b=1;b<3;++b) if (mag(patch.Sf()[f][b])>mag(patch.Sf()[f][a])) a=b;
                const label c=patch.faceCells()[f];
                const scalar coefficient=-patchCoefficients[f];
                if (patch.Sf()[f][a]>0) upper[a][c]=coefficient;
                else lower[a][c]=coefficient;
            }
        }
        for (label scan=0;scan<scans;++scan)
        for (direction axis=0;axis<3;++axis)
        {
            const direction a=scan%2 ? 2-axis:axis;
            if (mesh.solutionD()[a]<0) continue;
            const label length=shape[a],jump=strides[a];
            forAll(cells,flat)
            {
                if ((flat/jump)%length) continue;
                for (label i=0;i<length;++i)
                {
                    const label c=cells[flat+i*jump];lineCells[i]=c;
                    lineD[i]=diagonal[c];lineL[i]=lower[a][c];lineU[i]=upper[a][c];lineR[i]=rhs[c];
                    for (direction b=0;b<3;++b) if (b!=a && mesh.solutionD()[b]>=0)
                    {
                        if (minusCell[b][c]>=0) lineR[i]-=lower[b][c]*values[minusCell[b][c]];
                        if (plusCell[b][c]>=0) lineR[i]-=upper[b][c]*values[plusCell[b][c]];
                    }
                }
                if (grid.periodic(a) && length==1) lineD[0]+=lineL[0]+lineU[0];
                const scalar alpha=lineL[0],beta=lineU[length-1],gamma=-lineD[0];
                const bool cyclic=grid.periodic(a) && length>1;
                if (cyclic)
                { lineD[0]-=gamma;lineD[length-1]-=alpha*beta/gamma; }
                for (label i=1;i<length;++i)
                {
                    factor[i]=lineL[i]/lineD[i-1];
                    lineD[i]-=factor[i]*lineU[i-1];lineR[i]-=factor[i]*lineR[i-1];
                }
                lineR[length-1]/=lineD[length-1];
                for (label i=length-2;i>=0;--i) lineR[i]=(lineR[i]-lineU[i]*lineR[i+1])/lineD[i];
                if (cyclic)
                {
                    z=0;z[0]=gamma;z[length-1]=beta;
                    for (label i=1;i<length;++i) z[i]-=factor[i]*z[i-1];
                    z[length-1]/=lineD[length-1];
                    for (label i=length-2;i>=0;--i) z[i]=(z[i]-lineU[i]*z[i+1])/lineD[i];
                    const scalar correction=(lineR[0]+alpha*lineR[length-1]/gamma)
                        /(1+z[0]+alpha*z[length-1]/gamma);
                    for (label i=0;i<length;++i) lineR[i]-=correction*z[i];
                }
                for (label i=0;i<length;++i) values[lineCells[i]]=lineR[i];
            }
        }
        matrix.psi().constCast().primitiveFieldRef().replace(component,values);
    }
    matrix.psi().constCast().correctBoundaryConditions();
}

// fvMatrix's reusable scalar solver retains the PCG/DIC setup for the same A.
// Vector sequencing follows fvMatrixSolve.C::solveSegregated, with each
// component's unchanged matrix/interface setup retained between sweeps.
template<class Type>
class ffdIncrementSolver
{
    ffdCorrectionMatrix<Type>& matrix_;
    scalarField diagonal_,psiComponent_,sourceComponent_;
    Field<Type> totalSource_;
    typename Type::labelType valid_;
    lduInterfaceFieldPtrsList interfaces_;
    PtrList<FieldField<Field,scalar>> boundary_,internal_;
    PtrList<lduMatrix::solver> solvers_;
public:
    ffdIncrementSolver(ffdCorrectionMatrix<Type>& matrix,const dictionary& controls)
    : matrix_(matrix),diagonal_(matrix.diag()),
      psiComponent_(matrix.psi().size()),sourceComponent_(matrix.psi().size()),
      totalSource_(matrix.psi().size()),
      valid_(matrix.psi().mesh().template validComponents<Type>()),
      interfaces_(matrix.psi().boundaryField().scalarInterfaces()),
      boundary_(Type::nComponents),internal_(Type::nComponents),solvers_(Type::nComponents)
    {
        for (direction cmpt=0; cmpt<Type::nComponents; ++cmpt)
        {
            if (valid_[cmpt]==-1) continue;
            boundary_.set(cmpt,new FieldField<Field,scalar>(matrix_.boundaryCoeffs().component(cmpt)));
            internal_.set(cmpt,new FieldField<Field,scalar>(matrix_.internalCoeffs().component(cmpt)));
            matrix_.addBoundaryDiag(matrix_.diag(),cmpt);
            solvers_.set(cmpt,lduMatrix::solver::New
            (
                matrix_.psi().name()+pTraits<Type>::componentNames[cmpt],matrix_,
                boundary_[cmpt],internal_[cmpt],interfaces_,controls
            ).ptr());
            matrix_.diag()=diagonal_;
        }
    }

    void solve(const dictionary& controls)
    {
        auto& psi=matrix_.psi().constCast();
        SolverPerformance<Type> performance("fvMatrix<Type>::solveSegregated",psi.name());
        totalSource_=matrix_.source();
        matrix_.addBoundarySource(totalSource_);
        for (direction cmpt=0; cmpt<Type::nComponents; ++cmpt)
        {
            if (valid_[cmpt]==-1) continue;
            psiComponent_=psi.primitiveField().component(cmpt);
            matrix_.addBoundaryDiag(matrix_.diag(),cmpt);
            sourceComponent_=totalSource_.component(cmpt);
            {
                PrecisionAdaptor<solveScalar,scalar> source(sourceComponent_);
                ConstPrecisionAdaptor<solveScalar,scalar> component(psiComponent_);
                const label start=UPstream::nRequests();
                matrix_.initMatrixInterfaces(true,boundary_[cmpt],interfaces_,component(),source.ref(),cmpt);
                matrix_.updateMatrixInterfaces(true,boundary_[cmpt],interfaces_,component(),source.ref(),cmpt,start);
            }
            solvers_[cmpt].read(controls);
            const solverPerformance componentPerformance=solvers_[cmpt].solve(psiComponent_,sourceComponent_,cmpt);
            if (controls.getOrDefault<int>("log",SolverPerformance<Type>::debug))
                componentPerformance.print(Info.masterStream(matrix_.mesh().comm()));
            performance.replace(cmpt,componentPerformance);
            performance.solverName()=componentPerformance.solverName();
            psi.primitiveFieldRef().replace(cmpt,psiComponent_);
            matrix_.diag()=diagonal_;
        }
        psi.correctBoundaryConditions();
        psi.mesh().data().setSolverPerformance(psi.name(),performance);
    }
};

template<>
class ffdIncrementSolver<scalar>
{
    autoPtr<fvScalarMatrix::fvSolver> solver_;
public:
    ffdIncrementSolver(fvScalarMatrix& matrix,const dictionary& controls)
    : solver_(matrix.solver(controls)) {}
    void solve(const dictionary& controls) { solver_->solve(controls); }
};

class ffdMacroIteration
{
    const fvMesh& mesh_;
    ffdCharacteristicResponse response_;
    label sweeps_;
    scalar relaxation_, tolerance_, maxTraceCourant_, responseTime_;
    wordList patchTypes_;
    dictionary linear_;
    bool warmStart_,fixedMacroCorrectors_;
    word transport_,linearSolver_;
    label diffusionIterations_,diffusionCycles_,macroCorrectors_;
    labelList fixedCells_;
    mutable HashTable<scalarField> scalarStages_;
    mutable HashTable<vectorField> vectorStages_;

    scalarField& stageMemory(const word& name,const scalarField& initial) const
    {
        if (!scalarStages_.found(name)) scalarStages_.insert(name,initial);
        return scalarStages_[name];
    }

    vectorField& stageMemory(const word& name,const vectorField& initial) const
    {
        if (!vectorStages_.found(name)) vectorStages_.insert(name,initial);
        return vectorStages_[name];
    }

    dictionary fixedControls(const label iterations) const
    {
        dictionary result;
        result.add("solver",word("smoothSolver"));
        result.add("smoother",word("GaussSeidel"));
        // Native OpenFOAM negative nSweeps executes exactly this many sweeps.
        result.add("nSweeps",-iterations);
        result.add("tolerance",tolerance_);
        result.add("relTol",scalar(0));
        result.add("maxIter",iterations);
        return result;
    }

public:
    ffdMacroIteration
    (
        const fvMesh& mesh,const dictionary& controls,
        const labelList& fixedCells=labelList()
    )
    : mesh_(mesh), response_(mesh,controls.lookupOrDefault<word>("transportMesh","cartesian")=="polyhedral"),
      sweeps_(controls.lookupOrDefault<label>("sweeps",2)),
      relaxation_(controls.lookupOrDefault<scalar>("relaxation",0.8)),
      tolerance_(controls.lookupOrDefault<scalar>("tolerance",1e-12)),
      maxTraceCourant_(controls.lookupOrDefault<scalar>("maxTraceCourant",0)),
      responseTime_(controls.lookupOrDefault<scalar>("responseTime",0)),
      patchTypes_(mesh.boundary().size(),"fixedValue"),
      warmStart_(controls.lookupOrDefault<bool>("warmStart",false)),
      fixedMacroCorrectors_(controls.lookupOrDefault<bool>("fixedMacroCorrectors",false)),
      transport_(controls.lookupOrDefault<word>("transport","characteristic")),
      linearSolver_(controls.lookupOrDefault<word>("linearSolver","PCG")),
      diffusionIterations_(controls.lookupOrDefault<label>("diffusionIterations",20)),
      diffusionCycles_(controls.lookupOrDefault<label>("diffusionCycles",2)),
      macroCorrectors_(controls.lookupOrDefault<label>("macroCorrectors",0)),
      fixedCells_(fixedCells)
    {
        const word transportMesh=controls.lookupOrDefault<word>("transportMesh","cartesian");
        if (transportMesh!="cartesian" && transportMesh!="polyhedral")
            FatalIOErrorInFunction(controls) << "FFD transportMesh must be cartesian or polyhedral"
                << exit(FatalIOError);
        if (response_.polyhedral() && (transport_!="semiLagrangian"
            || linearSolver_=="lineGaussSeidel"))
            FatalIOErrorInFunction(controls) << "Polyhedral FFD requires semiLagrangian transport and an assembled-matrix diffusion solver"
                << exit(FatalIOError);
        if (sweeps_<1 || relaxation_<=0 || relaxation_>1 || tolerance_<=0)
            FatalIOErrorInFunction(controls) << "FFD requires sweeps>=1, "
                << "0<relaxation<=1 and tolerance>0" << exit(FatalIOError);
        if (maxTraceCourant_<0 || responseTime_<0
         || (maxTraceCourant_>0 && transport_!="semiLagrangian"))
            FatalIOErrorInFunction(controls)
                << "maxTraceCourant and responseTime must be nonnegative; "
                << "maxTraceCourant requires semiLagrangian"
                << exit(FatalIOError);
        if ((transport_!="characteristic" && transport_!="semiLagrangian")
         || (linearSolver_!="PCG" && linearSolver_!="fixedGaussSeidel" && linearSolver_!="fixedGAMG" && linearSolver_!="lineGaussSeidel")
         || diffusionIterations_<1 || diffusionCycles_<1 || macroCorrectors_<0
         || (fixedMacroCorrectors_ && macroCorrectors_==0))
            FatalIOErrorInFunction(controls)
                << "FFD transport must be characteristic or semiLagrangian; "
                << "linearSolver must be PCG, fixedGaussSeidel, fixedGAMG or lineGaussSeidel; require "
                << "diffusionIterations>=1, macroCorrectors>=0; "
                << "fixedMacroCorrectors requires macroCorrectors>0"
                << exit(FatalIOError);
        forAll(mesh_.boundary(),patchi)
            if (mesh_.boundary()[patchi].coupled() || mesh_.boundary()[patchi].type()=="empty")
                patchTypes_[patchi]=mesh_.boundary()[patchi].type();
        linear_.add("solver",word("PCG"));
        linear_.add("preconditioner",word("DIC"));
        linear_.add("tolerance",tolerance_);
        linear_.add("relTol",scalar(0));
        linear_.add("maxIter",label(1000));
        if (linearSolver_=="fixedGaussSeidel") linear_=fixedControls(diffusionIterations_);
        if (linearSolver_=="fixedGAMG")
        {
            linear_.set("solver",word("GAMG"));
            linear_.set("smoother",word("GaussSeidel"));
            linear_.set("minIter",diffusionCycles_);
            linear_.set("maxIter",diffusionCycles_);
            linear_.set("cacheAgglomeration",true);
            linear_.set("agglomerator",word("faceAreaPair"));
            linear_.set("nCellsInCoarsestLevel",label(10));
            linear_.set("mergeLevels",label(1));
            linear_.set("nPreSweeps",label(1));
            linear_.set("nPostSweeps",label(2));
        }
        Info<< "FFD characteristic preconditioner: transportMesh=" << transportMesh
            << ", grid shape=" << response_.shape()
            << ", sweeps=" << sweeps_ << ", relaxation=" << relaxation_
            << ", tolerance=" << tolerance_ << nl;
        if (warmStart_) Info<< "FFD diffusion stage warm start enabled" << nl;
        Info<< "FFD transport=" << transport_ << ", linearSolver=" << linearSolver_
            << ", diffusionIterations=" << diffusionIterations_
            << ", diffusionCycles=" << diffusionCycles_
            << ", macroCorrectors=" << macroCorrectors_
            << ", fixedMacroCorrectors=" << fixedMacroCorrectors_ << nl;
        if (maxTraceCourant_>0)
            Info<< "FFD residual backtrace Courant limit=" << maxTraceCourant_
                << "; physical deltaT remains unchanged" << nl;
    }

    label macroCorrectorBudget() const { return macroCorrectors_; }
    label sweeps() const { return sweeps_; }
    bool fixedMacroCorrectors() const { return fixedMacroCorrectors_; }

    template<class Type>
    void solve
    (
        fvMatrix<Type>& equation,
        GeometricField<Type,fvPatchField,volMesh>& field,
        const volVectorField& velocity,
        const volScalarField& weight,
        const surfaceScalarField& diffusivity
    ) const
    {
        if (gMin(weight.primitiveField())<=0)
            FatalErrorInFunction << "FFD equation weights must be positive" << exit(FatalError);
        const scalar responseDt =
            responseTime_ > 0 ? responseTime_ : mesh_.time().deltaTValue();
        const dimensionedScalar dt("ffdDeltaT",dimTime,responseDt);
        GeometricField<Type,fvPatchField,volMesh> increment
        (
            IOobject("ffdIncrement"+field.name(),mesh_.time().timeName(),mesh_,
                     IOobject::NO_READ,IOobject::NO_WRITE,false), mesh_,
            dimensioned<Type>("zero",field.dimensions(),pTraits<Type>::zero),patchTypes_
        );
        autoPtr<ffdCorrectionMatrix<Type>> correction;
        autoPtr<ffdIncrementSolver<Type>> solver;
        Field<Type> baseSource;
        Field<Type> scaled(field.size()),transported,scratch;
        Field<Type>* stage=warmStart_
            ? &stageMemory(field.name(),field.primitiveField()) : nullptr;
        for (label sweep=0; sweep<sweeps_; ++sweep)
        {
            const GeometricField<Type,fvPatchField,volMesh> residual(equation & field);
            scaled=residual.primitiveField();
            forAll(scaled,c) scaled[c]/=weight[c];
            // A prescribed-row RHS (e.g. grad(p)) is not an interior defect.
            // Do not backtrace it across the excluded/active interface.
            for (label c:fixedCells_) scaled[c]=pTraits<Type>::zero;
            const scalar defect=dt.value()*gMax(mag(scaled))
                /max(gMax(mag(field.primitiveField())),SMALL);
            if (defect<tolerance_) break;
            // No exponentials or transport workspace for an already solved field.
            if (!correction)
            {
                if (transport_=="semiLagrangian")
                {
                    scalar traceDt=dt.value();
                    if (maxTraceCourant_>0)
                    {
                        const scalar co=response_.maxCo(velocity,traceDt);
                        if (co>maxTraceCourant_) traceDt*=maxTraceCourant_/co;
                    }
                    response_.prepareSemiLagrangian(velocity,traceDt);
                }
                else response_.prepare(velocity,dt.value());
            }
            if (transport_=="semiLagrangian") response_.applySemiLagrangian(scaled,transported);
            else response_.applyPrepared(scaled,transported,scratch);
            if (stage)
            {
                increment.primitiveFieldRef()=*stage-field.primitiveField();
                increment.correctBoundaryConditions();
            }
            else
                increment=dimensioned<Type>("zero",field.dimensions(),pTraits<Type>::zero);
            for (label c:fixedCells_) increment[c]=pTraits<Type>::zero;
            if (!correction)
            {
                correction.reset(new ffdCorrectionMatrix<Type>
                (
                    fvm::Sp(weight/dt,increment)-fvm::laplacian(diffusivity,increment)
                ));
                if (!fixedCells_.empty())
                    correction->setValues
                    (fixedCells_,Field<Type>(fixedCells_.size(),pTraits<Type>::zero));
                baseSource=correction->source();
                if (linearSolver_!="lineGaussSeidel")
                    solver.reset(new ffdIncrementSolver<Type>(correction(),linear_));
            }
            forAll(transported,c)
            {
                const Type source=-weight[c]*transported[c];
                correction->source()[c]=baseSource[c]+mesh_.V()[c]*source;
            }
            for (label c:fixedCells_) correction->source()[c]=pTraits<Type>::zero;
            if (linearSolver_=="lineGaussSeidel")
                solveFFDLines(correction(),response_,diffusionIterations_);
            else solver->solve(linear_);
            if (stage) *stage=field.primitiveField()+increment.primitiveField();
            field.primitiveFieldRef()+=relaxation_*increment.primitiveField();
            field.correctBoundaryConditions();
        }
    }
};

}
#endif
