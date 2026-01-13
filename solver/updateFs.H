{
    const volScalarField& alphaW =
        mesh.lookupObject<volScalarField>("alpha.water");

    const scalar Tsol = Tsolid.value();
    const scalar Tliq = Tliquid.value();
    const scalar dT   = (Tliq - Tsol) + VSMALL;

    forAll(fs, celli)
    {
        const scalar aW = alphaW[celli];

        if (aW <= alphaCut)
        {
            fs[celli] = 0.0;
            continue;
        }

        const scalar Ti = T[celli];
        scalar fi;

        if (Ti <= Tsol)
            fi = 1.0;
        else if (Ti >= Tliq)
            fi = 0.0;
        else
        {
            scalar xi = (Ti - Tsol)/dT;
            xi = min(max(xi, 0.0), 1.0);
            fi = 0.5*(1.0 + Foam::cos(constant::mathematical::pi*xi));
        }

        fs[celli] = fi;   
    }

    fs.max(0.0);
    fs.min(1.0);

    forAll(fs, celli)
    {
        fs[celli] = min(fs[celli], alphaW[celli]);
    }

    const scalar fsRelax = 0.25;
    fs = (1.0 - fsRelax)*fsOld + fsRelax*fs;

    fs.correctBoundaryConditions();
}


