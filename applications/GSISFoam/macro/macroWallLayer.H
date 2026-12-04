// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef macroWallLayer_H
#define macroWallLayer_H
#include "fvCFD.H"
namespace Foam
{
inline boolList gsisMacroWallMask(const fvMesh& mesh,const label layers)
{
    boolList excluded(mesh.nCells(),false);
    if (layers<0) FatalErrorInFunction << "GSIS.macroWallLayers must be nonnegative" << exit(FatalError);
    if (!layers) return excluded;
    if (Pstream::parRun() || mesh.moving())
        FatalErrorInFunction << "macroWallLayers currently uses a serial static mesh" << exit(FatalError);
    forAll(mesh.boundary(),p) if (mesh.boundary()[p].type()=="wall")
        for (label c:mesh.boundary()[p].faceCells()) excluded[c]=true;
    for (label ring=1;ring<layers;++ring)
    {
        boolList next(excluded);
        forAll(mesh.neighbour(),f)
        {
            const label a=mesh.owner()[f],b=mesh.neighbour()[f];
            if (excluded[a]) next[b]=true;
            if (excluded[b]) next[a]=true;
        }
        excluded=next;
    }
    return excluded;
}
}
#endif
