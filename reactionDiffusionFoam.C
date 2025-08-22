#include "fvCFD.H"
#include "argList.H"
#include "timeSelector.H"
#include "IOdictionary.H"
#include "dimensionedScalar.H"
#include "volFields.H"
#include "fvcGrad.H"
#include "fvcLaplacian.H"
#include "fvcSmooth.H"
// #include "fvc/fvcPow.H" // REMOVED: Using sqr(CA) instead to avoid header issues

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // --- Create fields for concentrations ---
    volScalarField CA
    (
        IOobject
        (
            "CA",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    volScalarField CB
    (
        IOobject
        (
            "CB",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    // --- Read transport properties (diffusion coefficients) ---
    IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    // DAA (Self-diffusion coefficient for A)
    dimensionedScalar DAA
    (
        "DAA", transportProperties
    );

    // DAB (Cross-diffusion coefficient: flux of A due to gradient of B)
    dimensionedScalar DAB
    (
        "DAB", transportProperties
    );

    // DBA (Cross-diffusion coefficient: flux of B due to gradient of A)
    dimensionedScalar DBA
    (
        "DBA", transportProperties
    );

    // DBB (Self-diffusion coefficient for B)
    dimensionedScalar DBB
    (
        "DBB", transportProperties
    );

    // --- Read reaction properties (rate constants for Schnakenberg) ---
    IOdictionary reactionProperties
    (
        IOobject
        (
            "reactionProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    );

    // 'a' and 'b' for Schnakenberg model (dimensionless)
    dimensionedScalar a
    (
        "a", reactionProperties
    );

    dimensionedScalar b
    (
        "b", reactionProperties
    );

    // --- Add characteristic rate constant for dimensional consistency ---
    const dimensionedScalar k_char
    (
        "k_char",
        dimless/dimTime, // Dimensions: [0 0 -1 0 0 0 0] (1/s)
        1.0
    );

    // --- Debugging: Print Dimensions ---
    Info << "--- Field and Property Dimensions ---" << endl;
    Info << "CA dimensions: " << CA.dimensions() << endl;
    Info << "CB dimensions: " << CB.dimensions() << endl;
    Info << "DAA dimensions: " << DAA.dimensions() << endl;
    Info << "DAB dimensions: " << DAB.dimensions() << endl;
    Info << "DBA dimensions: " << DBA.dimensions() << endl;
    Info << "DBB dimensions: " << DBB.dimensions() << endl;
    Info << "a dimensions: " << a.dimensions() << endl;
    Info << "b dimensions: " << b.dimensions() << endl;
    Info << "k_char dimensions: " << k_char.dimensions() << endl;
    volScalarField RA = a + (- CA + sqr(CA)*CB) ; // Changed pow(CA, 2) to sqr(CA)* k_char
    volScalarField RB = b + (- sqr(CA)*CB) ;      // Changed pow(CA, 2) to sqr(CA)* k_char
    Info << "RA dimensions: " << RA.dimensions() << endl;
    Info << "RB dimensions: " << RB.dimensions() << endl;
    Info << "-----------------------------------" << endl << endl;

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "Starting time loop" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Calculate non-linear reaction terms (Schnakenberg Model) ---
        // RA = (a - CA + CA^2*CB) * k_char
        // RB = (b - CA^2*CB) * k_char
        // Using sqr(CA) for CA^2
        volScalarField RA = (a - CA + sqr(CA)*CB) * k_char; // Changed pow(CA, 2) to sqr(CA)
        volScalarField RB = (b - sqr(CA)*CB) * k_char;      // Changed pow(CA, 2) to sqr(CA)
        Info << "RA dimensions: " << RA.dimensions() << endl;
        Info << "RB dimensions: " << RB.dimensions() << endl;

        // --- Solve for CA ---
        // Equation: d(CA)/dt - div(DAA * grad(CA)) = RA + div(DAB * grad(CB))
        fvScalarMatrix CAEqn
        (
            fvm::ddt(CA)
          - fvm::laplacian(DAA, CA)
         ==
            RA
          + fvc::laplacian(DAB, CB)
        );
        CAEqn.solve();

        // --- Solve for CB ---
        // Equation: d(CB)/dt - div(DBB * grad(CB)) = RB + div(DBA * grad(CA))
        fvScalarMatrix CBEqn
        (
            fvm::ddt(CB)
          - fvm::laplacian(DBB, CB)
         ==
            RB
          + fvc::laplacian(DBA, CA)
        );
        CBEqn.solve();


        runTime.write();

        Info<< "Execution time = " << runTime.elapsedCpuTime() << " s"
            << "Clock time = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End" << endl;

    return 0;
}