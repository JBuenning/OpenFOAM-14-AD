// Note: coord_array is 1-based.

int USERD_get_part_coords
(
    int part_number,
    float **coord_array
)
{
    #ifdef ENSIGHTDEBUG
    Info<< "Entering: USERD_get_part_coords" << endl <<
        "part_number = " << part_number << endl << flush;
    #endif

    if (part_number == 1)
    {
        const vectorField& points = meshPtr->points();
        label nPoints = points.size();

        for (label indx=0; indx<nPoints; indx++)
        {
            coord_array[0][indx+1] = float(passiveValue(points[indx].x()));
            coord_array[1][indx+1] = float(passiveValue(points[indx].y()));
            coord_array[2][indx+1] = float(passiveValue(points[indx].z()));
        }
    }
    else if (part_number < nPatches+2)
    {
        label patchi = part_number-2;
        const polyBoundaryMesh& bMesh = meshPtr->poly().boundary();
        const vectorField& points = bMesh[patchi].points();
        label nPoints = points.size();

        for (label indx=0; indx<nPoints; indx++)
        {
            coord_array[0][indx+1] = float(passiveValue(points[indx].x()));
            coord_array[1][indx+1] = float(passiveValue(points[indx].y()));
            coord_array[2][indx+1] = float(passiveValue(points[indx].z()));
        }

    }
    else if (part_number == nPatches+2)
    {
        label indx = 1;

        forAllConstIter(lagrangian::Cloud<passiveParticle>, *sprayPtr, iter)
        {
            const point p = iter().position(*meshPtr);
            coord_array[0][indx] = float(passiveValue(p.x()));
            coord_array[1][indx] = float(passiveValue(p.y()));
            coord_array[2][indx] = float(passiveValue(p.z()));
            indx++;
        }

    }
    else
    {
        return Z_ERR;
    }

    #ifdef ENSIGHTDEBUG
    Info<< "Leaving: USERD_get_part_coords" << endl << flush;
    #endif

    return Z_OK;
}
