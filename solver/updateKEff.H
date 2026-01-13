{
    // ------------------------------------------------------------
    // Effektive Wärmeleitfähigkeit (nur Wasser / Eis)
    // ------------------------------------------------------------
    // Materialwert, abhängig vom Aggregatzustand
    // fs = 1   -> fest
    // fs = 0   -> flüssig

    kEff = fs*kSolid + (scalar(1) - fs)*kLiquid;

    // ------------------------------------------------------------
    // Numerische Sicherheit
    // ------------------------------------------------------------
    kEff.max
    (
        dimensionedScalar
        (
            "kMin",
            kEff.dimensions(),
            1e-6
        )
    );

    kEff.correctBoundaryConditions();
}
