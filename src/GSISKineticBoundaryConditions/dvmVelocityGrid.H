// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef dvmVelocityGrid_H
#define dvmVelocityGrid_H
#include "dictionary.H"
#include "vector.H"
#include "scalarList.H"
#include <cmath>

namespace Foam
{
// One definition is shared by molecular fields and their diffuse boundaries.
inline void readDvmVelocityGrid(const dictionary& dict,List<vector>& xi,scalarList& weights)
{
    const dictionary& v=dict.optionalSubDict("velocitySpace");
    const word rule=v.lookupOrDefault<word>("quadrature","midpoint");
    FixedList<scalarList,3> nodes, axisWeights;
    if (rule=="midpoint")
    {
        const vector low=v.lookupOrDefault<vector>("xiMin",vector(-1200,-1200,-1200));
        const vector high=v.lookupOrDefault<vector>("xiMax",vector(1200,1200,1200));
        const label n=v.lookupOrDefault<label>("nXiPerDim",5);
        for (direction a=0;a<3;++a)
        {
            if (n<3 || high[a]<=low[a])
                FatalErrorInFunction << "Midpoint velocitySpace needs nXiPerDim>=3 and xiMax>xiMin"
                    << exit(FatalError);
            const scalar delta=(high[a]-low[a])/n;
            nodes[a].setSize(n);axisWeights[a].setSize(n,delta);
            forAll(nodes[a],i) nodes[a][i]=low[a]+(i+.5)*delta;
        }
    }
    else FatalErrorInFunction << "velocitySpace.quadrature must be midpoint"
        << exit(FatalError);
    const label count=nodes[0].size()*nodes[1].size()*nodes[2].size();
    xi.setSize(count);weights.setSize(count);label dv=0;
    forAll(nodes[0],i) forAll(nodes[1],j) forAll(nodes[2],k)
    {
        xi[dv]=vector(nodes[0][i],nodes[1][j],nodes[2][k]);
        weights[dv++]=axisWeights[0][i]*axisWeights[1][j]*axisWeights[2][k];
    }
}
}
#endif
