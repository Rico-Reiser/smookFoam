const scalar alphaCut = 1e-3;  // value: 1e-3

// ============================================================
// alphaW nur EINMAL holen (muss vor erster Nutzung stehen!)
// ============================================================
const volScalarField& alphaW =
    mesh.lookupObject<volScalarField>("alpha.water");

volScalarField alphaHeqn
(
    IOobject
    (
        "alphaHeqn",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    max(alphaW, scalar(1e-6))
);

// --- 1) Temperatur konsistent aus h
T = Tref + h/cp;


// --- 3) fs_old explizit sichern
volScalarField fsOld
(
    IOobject
    (
        "fsOld",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fs
);

// --- 4) Solid fraction aus T aktualisieren
#include "updateFs.H"

// Clamp
fs.max(0.0);
fs.min(1.0);

// Sicherheit: fs <= alphaW  (HIER KEIN alphaW NOCHMAL DEFINIEREN!)
forAll(fs, celli)
{
    fs[celli] = min(fs[celli], alphaW[celli]);
}

fs.correctBoundaryConditions();

// --- 5) kEff aus fs
#include "updateKEff.H"

// --- 6) d(fs)/dt sauber berechnen
volScalarField dFsdt
(
    IOobject
    (
        "dFsdt",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    (fs - fsOld)/runTime.deltaT()
);

dFsdt *= pos(alphaW - alphaCut);

// ---- WICHTIG: DIMENSIONIERTE LIMITER!
// dimensionedScalar dFsdtMax("dFsdtMax", dimless/dimTime, 1e2);              // removed 10.01.26      
dimensionedScalar dFsdtMax("dFsdtMax", dimless/dimTime, 5.0);                 // added   10.01.26
dFsdt.min(dFsdtMax);
dFsdt.max(-dFsdtMax);

// --- 8) Latent heat: verhindert unphysiaklische Aufheizen                 
volScalarField mushyMask
(
    IOobject
    (
        "mushyMask",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
     pos(T - Tsolid) * pos(Tliquid - T) * pos(alphaW - alphaCut)            // removed 10.01.26
    // min(max((T - Tsolid)/(Tliquid - Tsolid + VSMALL), scalar(0)), scalar(1))
    //* pos(alphaW - alphaCut)                                                  // added   10.01.26
);

volScalarField Sh
(
    IOobject
    (
        "Sh",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho * L * dFsdt * mushyMask
);

// Debug phase change
{
    Info<< "--- DEBUG PHASE CHANGE ---\n";
    Info<< "Tsolid=" << Tsolid.value()
        << " Tliquid=" << Tliquid.value() << nl;

    Info<< "dFsdt[min,max] = ("
        << gMin(dFsdt) << ", " << gMax(dFsdt) << ")\n";

    Info<< "Sh[min,max] = ("
        << gMin(Sh) << ", " << gMax(Sh) << ")\n";

    //Info<< "mushyMask[min,max] = ("
    //    << gMin(mushyMask) << ", " << gMax(mushyMask) << ")\n";
}

// Debug vor Solve
Info<< "\n--- DEBUG BEFORE hEqn ---\n";
Info<< "time = " << runTime.timeName() << nl;
Info<< "alphaW[min,max] = (" << gMin(alphaW) << ", " << gMax(alphaW) << ")\n";
Info<< "phi[max]         = "
    << gMax(mag(phi)().primitiveField()) << nl;
Info<< "U[max]           = "
    << gMax(mag(U)().primitiveField()) << nl;
Info<< "rho[min,max]     = (" << gMin(rho) << ", " << gMax(rho) << ")\n";
Info<< "kEff[min,max]    = (" << gMin(kEff) << ", " << gMax(kEff) << ")\n";
Info<< "h[min,max]       = (" << gMin(h) << ", " << gMax(h) << ")\n";
Info<< "T[min,max]       = (" << gMin(T) << ", " << gMax(T) << ")\n";
// Info<< "fs[min,max]      = (" << gMin(fs) << ", " << gMax(fs) << ")\n";

// --- 6.2) Energiegleichung nur für Wasser lösen
fvScalarMatrix hEqn
(
    fvm::ddt(alphaHeqn*rho, h)
  + fvm::div(fvc::interpolate(alphaHeqn)*rhoPhi, h)
  - fvm::laplacian(alphaHeqn*kEff/cp, h)
 ==
    alphaW*Sh
);

hEqn.relax();
hEqn.solve();

// Debug nach Solve
// Info<< "--- DEBUG AFTER hEqn ---\n";
// Info<< "h[min,max]       = (" << gMin(h) << ", " << gMax(h) << ")\n";
// Info<< "T(min,max) pre   = (" << gMin(T) << ", " << gMax(T) << ")\n";
// Info<< "alphaW[min,max]  = (" << gMin(alphaW) << ", " << gMax(alphaW) << ")\n";

// --- 8) Temperatur aktualisieren
T = Tref + h/cp;
T.correctBoundaryConditions();

// label bottomID = mesh.boundaryMesh().findPatchID("bottom");

// if (bottomID != -1)
// {
//     Info<< "---- DEBUG BOTTOM PATCH ----" << nl;

//     Info<< "h bottom min/max = ("
//         << gMin(h.boundaryField()[bottomID])
//         << ", "
//         << gMax(h.boundaryField()[bottomID])
//         << ")" << nl;

//     Info<< "T bottom min/max = ("
//         << gMin(T.boundaryField()[bottomID])
//         << ", "
//         << gMax(T.boundaryField()[bottomID])
//         << ")" << nl;
// }
// else
// {
//     Warning<< "bottom patch not found!" << endl;
// }

