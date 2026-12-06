#include "vaneMotionSolver.H"
#include "syncTools.H"
#include "unitConversion.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(vaneMotionSolver, 0);
    addToRunTimeSelectionTable(motionSolver, vaneMotionSolver, dictionary);
}


Foam::vaneMotionSolver::vaneMotionSolver
(
    const word& name,
    const polyMesh& mesh,
    const dictionary& dict
)
:
    points0MotionSolver(name, mesh, dict, typeName),
    rotorRadius_(coeffDict().lookup<scalar>("rotorRadius")),
    statorRadius_(coeffDict().lookup<scalar>("statorRadius")),
    tipRadius_(coeffDict().lookup<scalar>("tipRadius")),
    statorOffset_(coeffDict().lookup<scalar>("statorOffset")),
    omega_
    (
        coeffDict().lookup<scalar>("rpm")
       *constant::mathematical::twoPi/60
    ),
    pointIDs_()
{
    boolList isStatic(mesh.nPoints(), false);

    const word staticZone
    (
        coeffDict().lookupOrDefault<word>("staticZone", word::null)
    );

    if (staticZone != word::null)
    {
        const label zonei = mesh.cellZones().findZoneID(staticZone);

        if (zonei < 0)
        {
            FatalErrorInFunction
                << "Cannot find cellZone " << staticZone
                << exit(FatalError);
        }

        const labelList& cellIDs = mesh.cellZones()[zonei];

        forAll(cellIDs, i)
        {
            const cell& c = mesh.cells()[cellIDs[i]];
            forAll(c, j)
            {
                const face& f = mesh.faces()[c[j]];
                forAll(f, k)
                {
                    isStatic[f[k]] = true;
                }
            }
        }

        syncTools::syncPointList(mesh, isStatic, orEqOp<bool>(), false);
    }

    DynamicList<label> ptIDs(mesh.nPoints());
    forAll(isStatic, i)
    {
        if (!isStatic[i])
        {
            ptIDs.append(i);
        }
    }
    pointIDs_.transfer(ptIDs);

    Info<< "vaneMotionSolver: moving "
        << returnReduce(pointIDs_.size(), sumOp<label>())
        << " points at " << omega_ << " rad/s" << endl;
}


Foam::vaneMotionSolver::~vaneMotionSolver()
{}


Foam::tmp<Foam::pointField> Foam::vaneMotionSolver::curPoints() const
{
    const scalar dPhi = omega_*mesh().time().value();

    tmp<pointField> tnewPoints(new pointField(points0_));
    pointField& newPoints = tnewPoints.ref();

    forAll(pointIDs_, i)
    {
        const label pointi = pointIDs_[i];
        const point& p0 = points0_[pointi];

        const scalar phi0 = Foam::atan2(p0.y(), p0.x());
        const scalar rad0 = Foam::sqrt(sqr(p0.x()) + sqr(p0.y()));
        const scalar phi = phi0 + dPhi;

        const scalar rhoT0 = rho(phi0, tipRadius_);
        const scalar rhoT = rho(phi, tipRadius_);

        scalar rad;

        if (rad0 <= rhoT0)
        {
            const scalar s =
                max(0, (rad0 - rotorRadius_)/(rhoT0 - rotorRadius_));

            rad = rotorRadius_ + s*(rhoT - rotorRadius_);
        }
        else
        {
            const scalar rhoS0 = rho(phi0, statorRadius_);
            const scalar rhoS = rho(phi, statorRadius_);

            const scalar s = min(1, (rad0 - rhoT0)/(rhoS0 - rhoT0));

            rad = rhoT + s*(rhoS - rhoT);
        }

        newPoints[pointi] =
            point(rad*Foam::cos(phi), rad*Foam::sin(phi), p0.z());
    }

    return tnewPoints;
}
