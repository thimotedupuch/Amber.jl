# Documentation assets

- [Circuit schematics](schematics/) contains the SVG and PNG exports for the repository examples. The [main README](../README.md#development) describes how to regenerate them.
- [Analog computing notes (French, PDF)](analogique/analogique.pdf) accompanies the AmberLearning implementation at revision `31a96f59`. The [Typst source](analogique/analogique.typ) cites French notes in `AmberLearning/` that are available at that revision. From `docs/analogique`, run `typst compile analogique.typ` to rebuild the PDF and `julia banc.jl` to run the standalone numerical example.
