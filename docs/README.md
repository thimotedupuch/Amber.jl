# Documentation assets

- [Circuit schematics](schematics/) contains the SVG and PNG exports for the repository examples. The [main README](../README.md#development) describes how to regenerate them.
- [Analog computing notes (French, PDF)](analogique/analogique.pdf) accompanies the AmberLearning implementation at revision `31a96f59`. The [Typst source](analogique/analogique.typ) cites French notes in `AmberLearning/` that are available at that revision. From `docs/analogique`, run `typst compile analogique.typ` to rebuild the PDF and `julia banc.jl` to run the standalone numerical example.
- [Charge, flux, and coupled windings](phase1_storage.md) documents the nonlinear storage and mutual inductance APIs.
- [Electronic catalogue](../AmberComponents/README.md) covers named pins, selection and portable requests.
- [Semiconductors](phase1_semiconductors.md) describes PNP, JFET and power MOSFET models.
