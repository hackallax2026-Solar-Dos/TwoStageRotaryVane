/*---------------------------------------------------------------------------*\
Class
    Foam::vaneMotionSolver

Description
    Analytic mesh motion for a sliding-vane machine (OpenFOAM-11).

    The moving mesh fills the crescent between a rotor (circle of radius
    rotorRadius about the origin) and a stator (circle of radius statorRadius
    about (statorOffset 0 0)). A thin tip layer lies between the "tip circle"
    (radius tipRadius about the stator centre) and the stator.

    Every moving point is advanced in angle about the rotor axis by omega*t and
    keeps its fractional radial position within its layer:
        chamber layer   rotor surface -> tip circle
        tip layer       tip circle    -> stator
    so the rotor surface and the vane sides rotate rigidly, the vane tips
    follow the stator at a constant clearance, and the outer boundary slides
    along the stator. Mesh topology never changes.

    Points used by cells of staticZone (the port stubs) do not move.

Usage (constant/dynamicMeshDict)
    mover
    {
        type            motionSolver;
        libs            ("libvaneMotion.so");
        motionSolver    vane;
        rotorRadius     0.014;
        statorRadius    0.020;
        tipRadius       0.01997;
        statorOffset    0.006;
        rpm             4000;      // rotation about +z
        staticZone      ports;
    }
\*---------------------------------------------------------------------------*/

#ifndef vaneMotionSolver_H
#define vaneMotionSolver_H

#include "points0MotionSolver.H"

namespace Foam
{

class vaneMotionSolver
:
    public points0MotionSolver
{
    // Private Data

        scalar rotorRadius_;
        scalar statorRadius_;
        scalar tipRadius_;
        scalar statorOffset_;
        scalar omega_;

        //- Points that move
        labelList pointIDs_;


    // Private Member Functions

        //- Distance from the rotor axis to a stator-centred circle of
        //  radius R, along the ray at angle phi
        inline scalar rho(const scalar phi, const scalar R) const
        {
            return
                statorOffset_*Foam::cos(phi)
              + Foam::sqrt(sqr(R) - sqr(statorOffset_*Foam::sin(phi)));
        }


public:

    //- Runtime type information
    TypeName("vane");

    vaneMotionSolver
    (
        const word& name,
        const polyMesh&,
        const dictionary&
    );

    vaneMotionSolver(const vaneMotionSolver&) = delete;

    virtual ~vaneMotionSolver();

    virtual tmp<pointField> curPoints() const;

    virtual void solve()
    {}

    void operator=(const vaneMotionSolver&) = delete;
};

}

#endif
