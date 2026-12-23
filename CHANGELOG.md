# Changelog

## 2.1.3 — 2026-12-24

### Wrong results

- **2.1.2 and earlier: a replacement could add hydrogens to the rest of the molecule.** In structures whose bonds were estimated from distances (metal complexes loaded from XYZ, "Skip chemistry", pasted XYZ of ions) every sp2 and sp carbon, C=O oxygen and nitrile nitrogen received extra hydrogens, so a phenyl ligand became a cyclohexyl. Only the new group receives hydrogens now. Check the atom count of such structures and make the replacement again. Molecules converted from 2D or loaded from XYZ with bond orders were not affected.

### Fixes

- The relaxation of the new group also sees other molecules in the structure, so the group no longer moves into a neighbour in a dimer or a host-guest complex.
- Constraints saved in the Constrained Optimization dialog keep their atoms when a heavy atom with hydrogens is replaced. Constraints on the replaced atom itself are removed, and the status line says so.

## 2.1.2 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.

## 2.1.1 — 2026-12-14

- Added `CITATION.cff` naming Hiromichi Yokoyama as the sole author, so the Zenodo record for this release carries correct creator metadata. Metadata only; no functional changes.

