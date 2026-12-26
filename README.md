# 3D Functional Group Replacer for MoleditPy

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22866924.svg)](https://doi.org/10.5281/zenodo.22866924)
[![CI](https://github.com/HiroYokoyama/moleditpy_3d_functional_group_replacer/actions/workflows/ci.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_3d_functional_group_replacer/actions/workflows/ci.yml)
[![License: GPL v3](https://img.shields.io/badge/License-LGPLv3-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.9%20%7C%203.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)](https://www.python.org/)
[![MoleditPy](https://img.shields.io/badge/MoleditPy-5.x-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)

An interactive, high-precision 3D molecular editing plugin for **[MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)**. Substitute any selected atom (such as a hydrogen or terminal group) with common functional groups in 3D space with automatic bond alignment and constrained force-field relaxation.

---

## Features

- **Two 3D Click Modes**: Use **Click to select** (default) to select a target and apply it with the Replace button, or **Click to replace** to apply the chosen group immediately on each viewport click.
- **Replace Terminal Hydrogen by Default**: The checked **Replace terminal hydrogen** option targets an explicit hydrogen directly, or the first attached terminal hydrogen when you click a heavy atom. Uncheck it to replace the clicked atom itself.
- **Native 3D Selected Atom Label**: Displays an on-screen yellow numbered point label (`"1"`) directly attached to the selected atom in the 3D view (identical to MoleditPy's native 3D geometry editing dialogs). Deselecting, replacing, or closing automatically removes the label.
- **60+ Curated Functional Groups**: Comprehensive library spanning:
  - *Alkyl & Aliphatic*: Methyl, Ethyl, n-Propyl, Isopropyl, n-Butyl, sec-Butyl, Isobutyl, tert-Butyl, Neopentyl, Cyclopropyl, Cyclopentyl, Cyclohexyl, Trifluoromethyl
  - *Alkenyl & Alkynyl*: Vinyl, Allyl, Ethynyl, Propargyl
  - *Aryl & Heteroaryl*: Phenyl, 4-Tolyl, 4-Methoxyphenyl, 4-Fluorophenyl, 4-Chlorophenyl, 4-Nitrophenyl, Benzyl, 2-Pyridyl, 3-Pyridyl, 4-Pyridyl, 2-Thienyl, 2-Furyl
  - *Oxygen & Carbonyl*: Hydroxyl, Methoxy, Ethoxy, Phenoxy, Formyl, Acetyl, Carboxyl, Methoxycarbonyl, Ethoxycarbonyl, Carbamoyl, Acetoxy, Trifluoroacetyl, Hydroperoxyl
  - *Nitrogen & Amine*: Amino, Methylamino, Dimethylamino, Acetamido, Cyano, Nitrile, Nitro, Nitroso, Hydrazinyl, Ureido, Guanidino, Azido, Cyanato, Isocyanato, Isothiocyanato
  - *Halogen*: Fluoro, Chloro, Bromo, Iodo
  - *Sulfur, Phosphorus & Boron*: Thiol, Methylsulfanyl, Methylsulfinyl, Methylsulfonyl, Sulfo, Sulfamoyl, Triflyl, Thiocyanato, Phosphono, Boryl
- **Real-Time Search by Name, Abbreviation or SMILES**: Filter groups instantly by category dropdown or by typing in the search box (e.g. typing `phenyl`, `amino`, `nitrile`, shorthand like `CF3`, `COOH`, `OMe`, `tBu`, or SMILES like `c1ccccc1`, `C(=O)O`, `C#N`).
- **Physically Realistic 3D Conformation**: Calculates the original bond vector from neighbor to target atom, aligns the attachment bond along this vector, and performs constrained **MMFF94 / UFF force field minimization** holding all parent atoms completely rigid.
- **Full Undo/Redo & State Persistence**: Pushes state checkpoints to MoleditPy's undo stack and preserves your last-used category, group, click mode, terminal hydrogen, and relaxation options between sessions.

Preferences are saved automatically in `functional_group_replacer_3d/settings.json`, following Section 2.7 of the MoleditPy V4 plugin development manual. The Plugin Installer preserves this file during updates. Opening a project or choosing File > New keeps these user preferences; project files do not store or override them. A missing or invalid settings file uses the defaults.

---

## Installation

### Via MoleditPy Plugin Installer (Recommended)
1. Open MoleditPy.
2. Navigate to **Plugins** > **Plugin Installer...** (or **Plugin Manager...**).
3. Search or locate **3D Functional Group Replacer** and click **Install**.

Alternatively, you can download it directly from the [MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=3D+Functional+Group+Replacer).

### Manual Installation
Clone or download this repository to any folder outside the plugins directory, then copy only the `functional_group_replacer_3d` package folder into your MoleditPy plugins directory:

```bat
:: On Windows (Command Prompt):
git clone https://github.com/HiroYokoyama/moleditpy_3d_functional_group_replacer.git
xcopy /E /I moleditpy_3d_functional_group_replacer\functional_group_replacer_3d %USERPROFILE%\.moleditpy\plugins\functional_group_replacer_3d
```

```bash
# On Linux/macOS:
git clone https://github.com/HiroYokoyama/moleditpy_3d_functional_group_replacer.git
mkdir -p ~/.moleditpy/plugins
cp -r moleditpy_3d_functional_group_replacer/functional_group_replacer_3d ~/.moleditpy/plugins/
```

Do not clone the repository into the plugins directory itself: MoleditPy would also load the repository's test and script files as plugins.

Restart MoleditPy or run **Plugins** > **Reload Plugins**.

---

## How to Use

1. Open a molecule in MoleditPy and enter the **3D View**.
2. Open the tool from **3D Edit** > **3D Functional Group Replacer...**.
3. **Choose a Functional Group**:
   - Filter by **Category** or type in the **Search** box (supports group names, abbreviations and SMILES).
   - Select the desired functional group from the dropdown list.
4. **Adjust Options**:
   - **Replace terminal hydrogen** starts checked. Click an explicit hydrogen to choose its bond direction, or click a heavy atom to use its attached terminal hydrogen with the lowest atom index. The heavy atom stays in place.
   - This option requires an explicit hydrogen bonded to a heavy atom. If none is available, the status bar explains why the click cannot be used.
   - Uncheck the option to replace the clicked atom itself. Replacing a heavy atom also removes its attached terminal hydrogens.
   - Keep **Relax group 3D geometry (MMFF/UFF)** checked for optimized geometry.
5. **Choose a Click Mode and Apply**:
   - **Click to select** (default): Click the target in the viewport. A yellow `"1"` label marks the atom that will be replaced, and the dialog shows its symbol and index. Press **Replace Selected Atom** to apply. Clicking the same target again or pressing **Clear Selection** deselects it.
   - **Click to replace**: Choose the group first, then click a target in the viewport to replace it immediately. Each successful click creates an undo checkpoint.
   - Switching the click mode or terminal hydrogen option clears the current selection.
   - Both modes embed the group in 3D and update the view automatically with full undo support (`Ctrl+Z`).

---

## Architecture

```text
moleditpy_3d_functional_group_replacer/
├── functional_group_replacer_3d/
│   ├── __init__.py                # Package metadata, lifecycle, and menu registration
│   ├── chemistry.py               # Core replacement algorithm & constrained 3D relaxation
│   ├── dialog.py                  # PySide6 UI, 3D pick event filter & PyVista label management
│   ├── groups.py                  # 50+ SMILES definitions and category index
│   ├── settings.py                # Validated, atomic companion JSON preferences
│   └── functional_group_replacer_3d.py # Backward-compatible re-export module
├── tests/
│   ├── test_functional_group_replacer_3d.py # Unit and GUI test suite
│   ├── test_api.py                # Static AST contract check against MoleditPy
│   └── plugin_api_checker.py      # AST API analysis tool
├── .github/
│   └── workflows/
│       ├── ci.yml                 # Multi-platform CI (Linux, Windows)
│       └── release.yml            # Automated GitHub release packaging
├── AGENTS.md                      # AI agent & contributor workflow guidelines
├── CONTRIBUTING.md                # Contribution guidelines
├── CODE_OF_CONDUCT.md             # Code of conduct
├── LICENSE                        # GNU Lesser General Public License v3.0
└── pyproject.toml                 # Package configuration
```


---

## Testing

Run the headless test suite:

```bash
python -m pytest tests/ -v
```

Run the API checker against the MoleditPy main app:

```bash
python -m pytest tests/test_api.py -v
```

---

## License

This project is licensed under the [GNU Lesser General Public License v3.0](LICENSE).

## Licensing scope

First-party code in this migration is LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and [dependency/provenance terms](LICENSING.md). Third-party components and historical releases retain their own terms.
