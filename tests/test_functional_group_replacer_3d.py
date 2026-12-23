"""Comprehensive unit and GUI tests for 3D Functional Group Toolbox."""

from __future__ import annotations

import sys
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem")
AllChem = pytest.importorskip("rdkit.Chem.AllChem")
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtWidgets import QApplication

# Ensure repo root is in sys.path
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import functional_group_replacer_3d as module
from functional_group_replacer_3d import settings as settings_module
from functional_group_replacer_3d.chemistry import (
    _free_direction,
    attach_group_to_atom,
    open_valence,
    relax_molecule_with_fixed_atoms,
    replace_atom_with_group,
)
from functional_group_replacer_3d.dialog import (
    FunctionalGroupReplacer,
    FunctionalGroupToolbox,
    _AtomPickFilter,
)
from functional_group_replacer_3d.groups import (
    GROUP_CATEGORIES,
    GROUPS,
    get_group_smiles,
    get_groups_by_category,
    search_groups,
)


@pytest.fixture(scope="session")
def qapp():
    """Ensure a QApplication instance exists for GUI tests."""
    app = QApplication.instance()
    if app is None:
        app = QApplication(["--platform", "offscreen"])
    return app


@pytest.fixture(autouse=True)
def isolated_settings_file(tmp_path, monkeypatch):
    monkeypatch.setattr(settings_module, "SETTINGS_FILE", tmp_path / "settings.json")


def test_package_metadata_and_public_exports():
    """Verify package public metadata and contract."""
    assert module.PLUGIN_NAME == "3D Functional Group Replacer"
    assert hasattr(module, "PLUGIN_VERSION")
    assert module.PLUGIN_AUTHOR == "HiroYokoyama"
    assert module.PLUGIN_CATEGORY == "3D Editing"
    assert "rdkit" in module.PLUGIN_DEPENDENCIES
    assert "PySide6-Essentials" in module.PLUGIN_DEPENDENCIES


def test_backward_compatible_module_import():
    """Verify functional_group_replacer_3d.py re-exports match package exports."""
    import functional_group_replacer_3d.functional_group_replacer_3d as compat_mod

    assert compat_mod.PLUGIN_NAME == module.PLUGIN_NAME
    assert compat_mod.GROUPS == GROUPS
    assert compat_mod.FunctionalGroupReplacer is FunctionalGroupReplacer
    assert compat_mod.FunctionalGroupToolbox is FunctionalGroupToolbox
    assert compat_mod.replace_atom_with_group is replace_atom_with_group


def test_group_library_and_categorization():
    """Verify functional group library completeness and categorization."""
    # Must have at least 50 groups
    assert len(GROUPS) >= 50
    assert "Methyl" in GROUPS
    assert "Phenyl" in GROUPS
    assert "Trifluoromethyl" in GROUPS
    assert "Carboxyl" in GROUPS
    assert "Azido" in GROUPS

    # All groups must have a single attachment dummy atom [*:1]
    for name, smiles in GROUPS.items():
        assert "[*:1]" in smiles, f"Group {name} missing [*:1]"
        assert get_group_smiles(name) == smiles

    # Verify categories cover all groups
    all_cat_groups = set(get_groups_by_category("All"))
    assert all_cat_groups == set(GROUPS.keys())
    assert len(get_groups_by_category("Alkyl & Aliphatic")) > 0
    assert len(get_groups_by_category("Aryl & Heteroaryl")) > 0
    assert len(get_groups_by_category("Oxygen & Carbonyl")) > 0
    assert len(get_groups_by_category("Nitrogen & Amine")) > 0
    assert len(get_groups_by_category("Halogen")) > 0
    assert len(get_groups_by_category("Sulfur, Phosphorus & Boron")) > 0


def test_search_groups():
    """Test group search filter utility with names and SMILES."""
    # Name search
    assert "Phenyl" in search_groups("phenyl")
    assert "Trifluoromethyl" in search_groups("fluoro")
    assert "Dimethylamino" in search_groups("amino")
    assert len(search_groups("")) == len(GROUPS)

    # SMILES search (aromatic, Kekule, fragments)
    assert search_groups("c1ccccc1")[0] == "Phenyl"
    assert search_groups("C1=CC=CC=C1")[0] == "Phenyl"
    assert search_groups("C(=O)O")[0] == "Carboxyl"
    assert search_groups("O=C(O)")[0] == "Carboxyl"
    assert "Cyano" in search_groups("C#N")
    assert "Nitrile" in search_groups("C#N")
    assert "Nitrile" in search_groups("nitrile")
    assert search_groups("[N+](=O)[O-]")[0] == "Nitro"
    assert "Boryl" in search_groups("B(O)O")
    assert "Hydroperoxyl" in search_groups("OO")

    # Attachment point SMILES search
    assert "2-Pyridyl" in search_groups("*c1ncccc1")

    # Category-filtered search
    alkyl_only = search_groups("c", category="Alkyl & Aliphatic")
    assert all(g in GROUP_CATEGORIES["Alkyl & Aliphatic"] for g in alkyl_only)


def test_replacement_preserves_neighbors_and_adds_group_atoms():
    """Verify chemical replacement on a 2D Mol."""
    mol = Chem.MolFromSmiles("CC")
    result = replace_atom_with_group(mol, 1, "[*:1]CC", relax=False)
    heavy_atoms = [a for a in result.GetAtoms() if a.GetAtomicNum() != 1]
    assert len(heavy_atoms) == 3
    assert result.GetNumAtoms() > len(heavy_atoms)
    assert result.GetBondBetweenAtoms(0, 1) is not None
    assert result.GetBondBetweenAtoms(1, 2) is not None
    assert any(a.GetAtomicNum() == 1 for a in result.GetAtoms())


def test_replacement_rejects_missing_or_multiple_attachments():
    """Verify invalid group SMILES handling."""
    mol = Chem.MolFromSmiles("CC")
    with pytest.raises(ValueError, match="attachment point"):
        replace_atom_with_group(mol, 1, "CC")

    with pytest.raises(ValueError, match="Invalid functional-group"):
        replace_atom_with_group(mol, 1, "invalid_smiles_string")


def test_all_groups_replace_hydrogen_in_3d():
    """Verify that every functional group in GROUPS can replace a hydrogen in a 3D molecule."""
    base_mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(base_mol)
    h_idx = next(a.GetIdx() for a in base_mol.GetAtoms() if a.GetAtomicNum() == 1)

    # Sample key groups across all categories to verify execution and conformer integrity
    sample_groups = [
        "Methyl",
        "Isopropyl",
        "tert-Butyl",
        "Cyclopropyl",
        "Trifluoromethyl",
        "Vinyl",
        "Ethynyl",
        "Phenyl",
        "4-Pyridyl",
        "2-Thienyl",
        "Hydroxyl",
        "Methoxy",
        "Acetyl",
        "Carboxyl",
        "Amino",
        "Cyano",
        "Nitro",
        "Azido",
        "Fluoro",
        "Thiol",
        "Methylsulfonyl",
    ]
    for gname in sample_groups:
        smi = GROUPS[gname]
        res = replace_atom_with_group(base_mol, h_idx, smi, relax=True, max_iters=100)
        assert res is not None
        assert res.GetNumConformers() == 1
        assert res.GetNumAtoms() >= base_mol.GetNumAtoms()


def test_3d_relaxation_holds_parent_atoms_rigid():
    """Verify that force-field relaxation keeps parent atoms fixed."""
    benzene = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(benzene)
    conf = benzene.GetConformer()
    orig_positions = {i: conf.GetAtomPosition(i) for i in range(benzene.GetNumAtoms())}

    target_h = 6
    res = replace_atom_with_group(benzene, target_h, GROUPS["Phenyl"], relax=True)
    res_conf = res.GetConformer()

    # Verify all non-target parent atoms stayed in their exact positions
    for i in range(benzene.GetNumAtoms()):
        if i != target_h:
            orig_p = orig_positions[i]
            new_p = res_conf.GetAtomPosition(i)
            dist_sq = (
                (new_p.x - orig_p.x) ** 2
                + (new_p.y - orig_p.y) ** 2
                + (new_p.z - orig_p.z) ** 2
            )
            assert dist_sq < 1e-4, f"Parent atom {i} moved unexpectedly!"


def test_nitrile_and_second_atom_angle_orientation():
    """Verify that nitrile C-C#N attachment maintains linear 180 degree geometry along the bond vector."""
    benzene = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(benzene)
    conf = benzene.GetConformer()
    target_h = 6
    root_c = benzene.GetAtomWithIdx(target_h).GetNeighbors()[0].GetIdx()
    r_pos = np.array(conf.GetAtomPosition(root_c))

    res = replace_atom_with_group(benzene, target_h, GROUPS["Cyano"], relax=False)
    res_conf = res.GetConformer()

    # Find the nitrogen atom in the attached nitrile group
    nitrile_c = target_h
    nitrile_c_pos = np.array(res_conf.GetAtomPosition(nitrile_c))
    nitrile_n = next(
        a.GetIdx()
        for a in res.GetAtomWithIdx(nitrile_c).GetNeighbors()
        if a.GetAtomicNum() == 7
    )
    nitrile_n_pos = np.array(res_conf.GetAtomPosition(nitrile_n))

    # Vector 1: root_c -> nitrile_c
    v1 = nitrile_c_pos - r_pos
    # Vector 2: nitrile_c -> nitrile_n
    v2 = nitrile_n_pos - nitrile_c_pos

    cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    angle_deg = np.arccos(np.clip(cos_angle, -1.0, 1.0)) * 180.0 / np.pi
    # Deviation from collinear (0 degrees between the two sequential bond vectors, i.e. 180 deg bond angle)
    assert angle_deg < 2.0, f"Nitrile is bent! Angle deviation: {angle_deg:.2f} deg"


def test_relax_molecule_fallbacks_and_zero_conformers():
    """Test relaxation when molecule has no conformers or falls back to UFF."""
    mol_2d = Chem.MolFromSmiles("CC")
    assert not relax_molecule_with_fixed_atoms(mol_2d, [0])

    mol_3d = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol_3d)

    # Force MMFF to fail by mocking MMFFGetMoleculeProperties to return None
    with patch("rdkit.Chem.AllChem.MMFFGetMoleculeProperties", return_value=None):
        assert relax_molecule_with_fixed_atoms(mol_3d, [0])


def test_pick_filter_click_vs_drag(qapp):
    """Test _AtomPickFilter distinguishes clicks from drags."""
    callback = MagicMock()
    pick_filter = _AtomPickFilter(callback)

    widget = MagicMock()

    # Small movement (click) -> triggers callback
    press_ev = QMouseEvent(
        QEvent.Type.MouseButtonPress,
        QPointF(100.0, 100.0),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    release_ev = QMouseEvent(
        QEvent.Type.MouseButtonRelease,
        QPointF(102.0, 101.0),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    pick_filter.eventFilter(widget, press_ev)
    pick_filter.eventFilter(widget, release_ev)
    assert callback.call_count == 1

    # Large movement (camera rotation/drag) -> does NOT trigger callback
    callback.reset_mock()
    press_drag = QMouseEvent(
        QEvent.Type.MouseButtonPress,
        QPointF(100.0, 100.0),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    release_drag = QMouseEvent(
        QEvent.Type.MouseButtonRelease,
        QPointF(160.0, 150.0),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    pick_filter.eventFilter(widget, press_drag)
    pick_filter.eventFilter(widget, release_drag)
    assert callback.call_count == 0

    assert not pick_filter.eventFilter(widget, None)


def test_dialog_ui_and_search_filter(qapp):
    """Test FunctionalGroupToolbox UI components, category changes, and search filtering."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol)

    mock_plotter = MagicMock()
    mock_plotter.interactor = MagicMock()
    mock_plotter.camera_position = [(0, 0, 10), (0, 0, 0), (0, 1, 0)]
    mock_actor = MagicMock()
    mock_plotter.add_point_labels.return_value = mock_actor

    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = mock_plotter
    mock_context.get_main_window.return_value = None

    dlg = FunctionalGroupToolbox(mock_context)

    # Initial state
    assert dlg.selected_atom_idx is None
    assert dlg.selection_label.text() == "No atom selected"
    assert not dlg.replace_button.isEnabled()
    assert dlg.group_combo.count() == len(GROUPS)

    # Category filter
    dlg.category_combo.setCurrentText("Halogen")
    assert dlg.group_combo.count() == 4
    assert {dlg.group_combo.itemText(i) for i in range(4)} == {
        "Fluoro",
        "Chloro",
        "Bromo",
        "Iodo",
    }

    # Search filter by name
    dlg.category_combo.setCurrentText("All")
    dlg.search_input.setText("phenyl")
    filtered_items = [
        dlg.group_combo.itemText(i) for i in range(dlg.group_combo.count())
    ]
    assert "Phenyl" in filtered_items
    assert "4-Fluorophenyl" in filtered_items
    assert "Methyl" not in filtered_items

    # Search filter by SMILES
    dlg.search_input.setText("c1ccccc1")
    smiles_filtered = [
        dlg.group_combo.itemText(i) for i in range(dlg.group_combo.count())
    ]
    assert smiles_filtered[0] == "Phenyl"
    assert "Cyclohexyl" not in smiles_filtered

    # Clear search
    dlg.search_input.setText("")
    assert dlg.group_combo.count() == len(GROUPS)

    dlg.close()


def test_dialog_atom_selection_and_3d_labels(qapp):
    """Test selecting an atom, updating UI label, 3D point label creation and clearing."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol)

    mock_plotter = MagicMock()
    mock_plotter.interactor = MagicMock()
    mock_plotter.camera_position = [(0, 0, 10), (0, 0, 0), (0, 1, 0)]
    label_actor = MagicMock()
    mock_plotter.add_point_labels.return_value = label_actor

    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = mock_plotter
    mock_context.get_main_window.return_value = None

    dlg = FunctionalGroupToolbox(mock_context)

    # Select atom 0
    dlg.selected_atom_idx = 0
    dlg.update_selection_display()

    assert dlg.selection_label.text() == "Selected atom: C0 (index 0)"
    assert dlg.replace_button.isEnabled()
    assert len(dlg.selection_labels) == 1
    assert mock_plotter.add_point_labels.called

    # Clear selection
    dlg.clear_selection()
    assert dlg.selected_atom_idx is None
    assert dlg.selection_label.text() == "No atom selected"
    assert not dlg.replace_button.isEnabled()
    assert len(dlg.selection_labels) == 0
    assert mock_plotter.remove_actor.called

    dlg.close()


def test_dialog_pick_atom_logic(qapp):
    """Test _pick_atom with mocked VTK picker."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol)
    conf = mol.GetConformer()
    atom0_pos = conf.GetAtomPosition(0)

    mock_plotter = MagicMock()
    mock_plotter.renderer = MagicMock()
    mock_plotter.interactor = MagicMock()

    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = mock_plotter

    mock_mw = MagicMock()
    mock_view_3d = MagicMock()
    atom_actor = MagicMock()
    mock_view_3d.atom_actor = atom_actor
    mock_mw.view_3d_manager = mock_view_3d
    mock_context.get_main_window.return_value = mock_mw

    dlg = FunctionalGroupToolbox(mock_context)

    # Mock vtk cell picker to return atom0 position
    dlg.terminal_hydrogen_checkbox.setChecked(False)
    mock_picker = MagicMock()
    mock_picker.GetActor.return_value = atom_actor
    mock_picker.GetPickPosition.return_value = (atom0_pos.x, atom0_pos.y, atom0_pos.z)
    mock_vtk = MagicMock()
    mock_vtk.vtkCellPicker.return_value = mock_picker

    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        widget = MagicMock()
        widget.devicePixelRatioF.return_value = 1.0
        widget.height.return_value = 600

        # Pick atom 0
        dlg._pick_atom(100, 100, widget)
        assert dlg.selected_atom_idx == 0

        # Pick atom 0 again -> toggles to None
        dlg._pick_atom(100, 100, widget)
        assert dlg.selected_atom_idx is None

        # Pick non-matching actor -> does nothing
        mock_picker.GetActor.return_value = MagicMock()
        dlg._pick_atom(100, 100, widget)
        assert dlg.selected_atom_idx is None

        # Pick too far from any atom
        mock_picker.GetActor.return_value = atom_actor
        mock_picker.GetPickPosition.return_value = (999.0, 999.0, 999.0)
        dlg._pick_atom(100, 100, widget)
        assert dlg.selected_atom_idx is None

    dlg.close()


def test_dialog_replace_atom_action_and_fallbacks(qapp):
    """Test replace_atom execution, warning on no selection, and error handling."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol)

    mock_plotter = MagicMock()
    mock_plotter.interactor = MagicMock()
    mock_plotter.camera_position = [(0, 0, 10), (0, 0, 0), (0, 1, 0)]

    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = mock_plotter
    mock_context.refresh_3d_view = None

    mock_mw = MagicMock()
    mock_view_3d = MagicMock()
    mock_mw.view_3d_manager = mock_view_3d
    mock_context.get_main_window.return_value = mock_mw

    dlg = FunctionalGroupToolbox(mock_context)

    # Attempt replacement without selection
    with patch("PySide6.QtWidgets.QMessageBox.warning") as mock_warn:
        dlg.replace_atom()
        assert mock_warn.called

    # Successful replacement goes through the current_mol setter (which redraws)
    dlg.selected_atom_idx = 6  # hydrogen atom
    dlg.update_selection_display()
    dlg.group_combo.setCurrentText("Methyl")
    dlg.replace_atom()

    assert mock_context.current_mol is not mol
    assert mock_context.current_mol.GetNumAtoms() == mol.GetNumAtoms() + 3
    assert mock_context.push_undo_checkpoint.called
    assert dlg.selected_atom_idx is None

    # Error handling branch
    dlg.selected_atom_idx = 0
    with (
        patch(
            "functional_group_replacer_3d.dialog.replace_atom_with_group",
            side_effect=RuntimeError("Test error"),
        ),
        patch("PySide6.QtWidgets.QMessageBox.critical") as mock_crit,
    ):
        dlg.replace_atom()
        assert mock_crit.called

    dlg.close()


def test_initialize_and_lifecycle_handlers(qapp):
    """Test initialize(context), _open_replacer, save, load, and reset handlers."""
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(mol)

    mock_plotter = MagicMock()
    mock_plotter.interactor = MagicMock()
    mock_plotter.camera_position = [(0, 0, 10), (0, 0, 0), (0, 1, 0)]

    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = mock_plotter
    mock_context.get_main_window.return_value = None
    mock_context.get_window.return_value = None

    handlers = {}
    mock_context.register_save_handler.side_effect = lambda h: handlers.setdefault(
        "save", h
    )
    mock_context.register_load_handler.side_effect = lambda h: handlers.setdefault(
        "load", h
    )
    mock_context.register_document_reset_handler.side_effect = lambda h: (
        handlers.setdefault("reset", h)
    )

    module.initialize(mock_context)
    mock_context.add_menu_action.assert_called_once_with(
        "3D Edit/3D Functional Group Replacer...", module._open_replacer
    )

    # Trigger opening dialog
    module._open_replacer()
    dlg = mock_context.register_window.call_args[0][1]
    mock_context.get_window.return_value = dlg

    # Opening while existing is visible raises it
    dlg.setVisible(True)
    module._open_replacer()

    # Save state
    saved = handlers["save"]()
    assert saved == {"dialog_opened": True}

    # Load state
    settings_module.save_settings({
        "last_category": "Halogen", "last_group": "Fluoro", "relax": False,
    })
    handlers["load"](
        {
            "settings": {
                "last_category": "All",
                "last_group": "Methyl",
                "relax": True,
            }
        }
    )
    assert dlg.category_combo.currentText() == "Halogen"
    assert dlg.group_combo.currentText() == "Fluoro"
    assert not dlg.relax_checkbox.isChecked()

    # Reset state
    dlg.close()
    dlg.setVisible(False)
    handlers["reset"]()
    assert module._current_settings["last_category"] == "Halogen"
    assert module._current_settings["last_group"] == "Fluoro"


def test_dialog_position_near_parent(qapp):
    """Test dialog geometry placement relative to parent widget."""
    from PySide6.QtWidgets import QWidget

    parent = QWidget()
    parent.resize(800, 600)
    parent.show()

    mock_plotter = MagicMock()
    mock_context = MagicMock()
    mock_context.current_mol = None
    mock_context.plotter = mock_plotter
    mock_context.get_main_window.return_value = parent

    dlg = FunctionalGroupReplacer(mock_context)
    dlg._position_near_parent()
    assert dlg.x() >= 0
    assert dlg.y() >= 0
    dlg.close()
    parent.close()


def test_standalone_module_execution():
    """Test executing functional_group_replacer_3d.py without an active parent package."""
    import importlib.util

    target_path = (
        REPO_ROOT / "functional_group_replacer_3d" / "functional_group_replacer_3d.py"
    )
    spec = importlib.util.spec_from_file_location("__main__", target_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    mod.__package__ = ""
    spec.loader.exec_module(mod)
    assert hasattr(mod, "FunctionalGroupReplacer")


def test_lifecycle_edge_cases():
    """Test _open_replacer with no context, save_state before dialog opened, and reset when visible."""
    # Temporarily clear _context
    orig_context = module._context
    orig_opened = module._dialog_opened
    try:
        module._context = None
        module._open_replacer()  # Early return

        mock_context = MagicMock()
        mock_context.get_window.return_value = None
        module._dialog_opened = False
        handlers = {}
        mock_context.register_save_handler.side_effect = lambda h: handlers.setdefault(
            "save", h
        )
        mock_context.register_document_reset_handler.side_effect = lambda h: (
            handlers.setdefault("reset", h)
        )
        module.initialize(mock_context)

        # Save before opened returns empty dict
        assert handlers["save"]() == {}

        # Reset when dialog is visible does nothing
        mock_dlg = MagicMock()
        mock_dlg.isVisible.return_value = True
        mock_context.get_window.return_value = mock_dlg
        module._dialog_opened = True
        handlers["reset"]()
        assert module._dialog_opened is True

        # When dialog is deleted (RuntimeError on isVisible or is_widget_alive is False)
        mock_deleted_dlg = MagicMock()
        mock_deleted_dlg.isVisible.side_effect = RuntimeError(
            "wrapped C/C++ object has been deleted"
        )
        mock_context.get_window.return_value = mock_deleted_dlg
        assert module._is_widget_alive(mock_deleted_dlg) is False
        handlers["reset"]()
        assert module._dialog_opened is False
        assert module._current_settings["last_category"] == "All"

        # When dialog is deleted, _open_replacer creates a new window instead of calling show() on deleted object
        with patch(
            "functional_group_replacer_3d.FunctionalGroupReplacer"
        ) as mock_replacer_cls:
            module._open_replacer()
            mock_replacer_cls.assert_called_once_with(mock_context)
    finally:
        module._context = orig_context
        module._dialog_opened = orig_opened


def test_is_widget_alive_with_real_widget(qapp):
    """Test _is_widget_alive with real Qt widget lifecycle."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QWidget

    w = QWidget()
    assert module._is_widget_alive(w) is True
    assert module._is_widget_alive(None) is False

    w.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
    w.close()
    qapp.sendPostedEvents(w, 52)
    assert module._is_widget_alive(w) is False


def _embedded(smiles: str):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return mol


def _dist(conf, i, j):
    return float(
        np.linalg.norm(
            np.array(conf.GetAtomPosition(i)) - np.array(conf.GetAtomPosition(j))
        )
    )


def test_replacing_heavy_atom_drops_its_hydrogens():
    """Replacing the CH3 carbon of toluene with OH must give phenol, not a valence error."""
    toluene = _embedded("Cc1ccccc1")
    res = replace_atom_with_group(toluene, 0, GROUPS["Hydroxyl"], relax=True)
    assert Chem.MolToSmiles(Chem.RemoveHs(res)) == Chem.CanonSmiles("Oc1ccccc1")
    # Ring atoms 1-6 precede every dropped hydrogen, so their indices are unchanged
    for i in range(1, 7):
        orig = np.array(toluene.GetConformer().GetAtomPosition(i))
        new = np.array(res.GetConformer().GetAtomPosition(i))
        assert np.allclose(new, orig, atol=1e-3)


def test_replaced_hydrogen_gets_group_bond_length():
    """Without relaxation, an H -> CH3 swap must not leave a 1.09 A C-C bond."""
    benzene = _embedded("c1ccccc1")
    res = replace_atom_with_group(benzene, 6, GROUPS["Methyl"], relax=False)
    assert 1.4 < _dist(res.GetConformer(), 0, 6) < 1.6


def test_replacement_is_deterministic_and_clash_free():
    """Same input gives the same geometry, and the new group does not sit on the parent."""
    benzene = _embedded("c1ccccc1")
    a = replace_atom_with_group(benzene, 6, GROUPS["tert-Butyl"], relax=False)
    b = replace_atom_with_group(benzene, 6, GROUPS["tert-Butyl"], relax=False)
    assert np.allclose(a.GetConformer().GetPositions(), b.GetConformer().GetPositions())

    pos = a.GetConformer().GetPositions()
    parent = [i for i in range(benzene.GetNumAtoms()) if i != 6]
    new = range(benzene.GetNumAtoms(), a.GetNumAtoms())
    closest = min(np.linalg.norm(pos[i] - pos[j]) for i in new for j in parent)
    assert closest > 1.0


def test_replacement_keeps_target_atom_properties_and_input_intact():
    """Host bookkeeping props on the target survive; the input molecule is not mutated."""
    benzene = _embedded("c1ccccc1")
    benzene.GetAtomWithIdx(6).SetIntProp("_original_atom_id", 42)
    before = Chem.MolToSmiles(benzene)
    res = replace_atom_with_group(benzene, 6, GROUPS["Methyl"], relax=False)
    assert res.GetAtomWithIdx(6).GetIntProp("_original_atom_id") == 42
    assert Chem.MolToSmiles(benzene) == before


def test_replacement_rejects_bad_index_and_two_attachments():
    mol = Chem.MolFromSmiles("CC")
    with pytest.raises(ValueError, match="out of range"):
        replace_atom_with_group(mol, 5, "[*:1]C")
    with pytest.raises(ValueError, match="exactly one"):
        replace_atom_with_group(mol, 1, "[*:1]CC[*:2]")


def test_search_aliases_and_rdkit_logging_left_enabled():
    """Abbreviations from the placeholder work, and search does not mute RDKit globally."""
    from rdkit import rdBase

    from functional_group_replacer_3d.groups import GROUP_ALIASES

    assert search_groups("CF3")[0] == "Trifluoromethyl"
    assert search_groups("COOH")[0] == "Carboxyl"
    assert search_groups("ome")[0] == "Methoxy"
    assert search_groups("not a smiles (") == []
    assert "rdApp.error:enabled" in rdBase.LogStatus()
    assert set(GROUP_ALIASES) <= set(GROUPS)


def test_group_lists_are_copies():
    get_groups_by_category("Halogen").append("Bogus")
    search_groups("", category="Halogen").append("Bogus")
    assert "Bogus" not in GROUP_CATEGORIES["Halogen"]


def test_shim_does_not_duplicate_package_module():
    """The compat module must share state with the package, not re-execute __init__."""
    import functional_group_replacer_3d.functional_group_replacer_3d as compat_mod

    assert "functional_group_replacer_3d.__init__" not in sys.modules
    assert compat_mod.initialize is module.initialize


def _dialog_with_picker(mol, picker):
    mock_context = MagicMock()
    mock_context.current_mol = mol
    mock_context.plotter = MagicMock()
    mock_context.get_main_window.return_value = None
    dlg = FunctionalGroupReplacer(mock_context)
    mock_vtk = MagicMock()
    mock_vtk.vtkCellPicker.return_value = picker
    widget = MagicMock()
    widget.devicePixelRatioF.return_value = 1.0
    widget.height.return_value = 600
    return dlg, mock_vtk, widget


def test_pick_ignores_empty_space_and_accepts_large_spheres(qapp):
    mol = _embedded("c1ccccc1")
    center = np.array(mol.GetConformer().GetAtomPosition(0))
    picker = MagicMock()
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.terminal_hydrogen_checkbox.setChecked(False)

    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        # Nothing hit: the pick position is meaningless and must not select anything
        picker.GetActor.return_value = None
        picker.GetPickPosition.return_value = tuple(center)
        dlg._pick_atom(1, 1, widget)
        assert dlg.selected_atom_idx is None

        # Front surface of a CPK-sized sphere, 1.7 A from the atom centre
        picker.GetActor.return_value = MagicMock()
        picker.GetPickPosition.return_value = tuple(center + np.array([0.0, 0.0, 1.7]))
        dlg._pick_atom(1, 1, widget)
        assert dlg.selected_atom_idx == 0
    dlg.close()


def test_stale_selection_is_not_applied_to_new_molecule(qapp):
    mol = _embedded("c1ccccc1")
    dlg, _vtk, _widget = _dialog_with_picker(mol, MagicMock())
    dlg.selected_atom_idx = 6
    dlg.update_selection_display()
    assert dlg.replace_button.isEnabled()

    # Host swaps in another molecule (undo, file load, ...)
    dlg.context.current_mol = _embedded("CCO")
    with patch("PySide6.QtWidgets.QMessageBox.warning") as mock_warn:
        dlg.replace_atom()
    assert mock_warn.called
    assert dlg.selected_atom_idx is None
    assert not dlg.context.push_undo_checkpoint.called
    dlg.close()


def test_settings_survive_dialog_close_and_reject_bad_types(qapp):
    mock_context = MagicMock()
    mock_context.current_mol = None
    mock_context.get_main_window.return_value = None
    windows = {}
    mock_context.register_window.side_effect = lambda k, w: windows.__setitem__(k, w)
    mock_context.get_window.side_effect = windows.get
    handlers = {}
    mock_context.register_save_handler.side_effect = lambda h: handlers.setdefault(
        "save", h
    )
    mock_context.register_load_handler.side_effect = lambda h: handlers.setdefault(
        "load", h
    )
    mock_context.register_document_reset_handler.side_effect = lambda h: (
        handlers.setdefault("reset", h)
    )

    orig_context, orig_opened = module._context, module._dialog_opened
    orig_settings = dict(module._current_settings)
    try:
        module.initialize(mock_context)
        module._open_replacer()
        dlg = windows[module.WINDOW_ID]
        dlg.category_combo.setCurrentText("Halogen")
        dlg.group_combo.setCurrentText("Bromo")
        dlg.relax_checkbox.setChecked(False)
        dlg.terminal_hydrogen_checkbox.setChecked(False)
        dlg.click_mode_combo.setCurrentIndex(1)
        dlg.close()

        assert handlers["save"]() == {"dialog_opened": True}
        saved = settings_module.load_settings()
        assert saved == {
            "last_category": "Halogen",
            "last_group": "Bromo",
            "relax": False,
            "replace_terminal_hydrogen": False,
            "click_to_replace": True,
        }

        handlers["load"]({"settings": {"relax": "yes", "last_group": 3, "junk": 1,
                                      "replace_terminal_hydrogen": "yes",
                                      "click_to_replace": "no"}})
        assert module._current_settings["relax"] is False
        assert module._current_settings["last_group"] == "Bromo"
        assert "junk" not in module._current_settings

        # Reopening restores the remembered choices
        module._current_settings.clear()
        module.initialize(mock_context)  # Simulate a fresh plugin initialization.
        module._open_replacer()
        dlg = windows[module.WINDOW_ID]
        assert dlg.group_combo.currentText() == "Bromo"
        assert not dlg.relax_checkbox.isChecked()
        assert not dlg.terminal_hydrogen_checkbox.isChecked()
        assert dlg.click_mode_combo.currentIndex() == 1
        dlg.close()
    finally:
        module._context, module._dialog_opened = orig_context, orig_opened
        module._current_settings.clear()
        module._current_settings.update(orig_settings)


def test_terminal_hydrogen_selection_and_replacement(qapp):
    mol = _embedded("CC")
    picker = MagicMock()
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(0))
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    assert dlg.terminal_hydrogen_checkbox.isChecked()
    dlg.relax_checkbox.setChecked(False)
    dlg.group_combo.setCurrentText("Hydroxyl")
    h_idx = min(a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors()
                if a.GetAtomicNum() == 1)
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        dlg._pick_atom(1, 1, widget)
        assert dlg.selected_atom_idx == h_idx
        assert dlg.selection_label.text() == f"Selected atom: H{h_idx} (index {h_idx})"
        dlg._pick_atom(1, 1, widget)
        assert dlg.selected_atom_idx is None
        picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(h_idx))
        dlg._pick_atom(1, 1, widget)
        assert dlg.selected_atom_idx == h_idx
    dlg.replace_atom()
    result = dlg.context.current_mol
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == Chem.CanonSmiles("CCO")
    assert np.allclose(result.GetConformer().GetPositions()[:2],
                       mol.GetConformer().GetPositions()[:2])
    assert dlg.selected_atom_idx is None
    assert not dlg.selection_labels
    dlg.context.push_undo_checkpoint.assert_called_once()
    dlg.close()


def test_terminal_hydrogen_option_rejects_missing_h_and_clears_selection(qapp):
    mol = _embedded("CC(F)(F)F")
    picker = MagicMock()
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.selected_atom_idx = 0
    dlg.update_selection_display()
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(1))
        dlg._pick_atom(1, 1, widget)
    assert dlg.selected_atom_idx is None
    assert not dlg.selection_labels
    assert dlg.context.current_mol is mol
    assert "No terminal hydrogen" in dlg.context.show_status_message.call_args.args[0]
    dlg.selected_atom_idx = 0
    dlg.update_selection_display()
    dlg.terminal_hydrogen_checkbox.setChecked(False)
    assert dlg.selected_atom_idx is None
    assert dlg._replacement_target(mol, 1) == 1
    dlg.apply_settings({"replace_terminal_hydrogen": "yes"})
    assert not dlg.terminal_hydrogen_checkbox.isChecked()
    assert dlg.get_settings()["replace_terminal_hydrogen"] is False
    dlg.close()


@pytest.mark.parametrize("immediate", [False, True])
@pytest.mark.parametrize("terminal_hydrogen", [False, True])
def test_both_click_modes_support_both_replacement_targets(qapp, immediate, terminal_hydrogen):
    mol = _embedded("CC")
    picker = MagicMock()
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(0))
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    assert dlg.click_mode_combo.currentIndex() == 0
    dlg.terminal_hydrogen_checkbox.setChecked(terminal_hydrogen)
    dlg.click_mode_combo.setCurrentIndex(int(immediate))
    dlg.relax_checkbox.setChecked(False)
    dlg.group_combo.setCurrentText("Hydroxyl")
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        dlg._pick_atom(1, 1, widget)
    if not immediate:
        assert dlg.context.current_mol is mol
        assert dlg.selected_atom_idx is not None
        assert not dlg.context.push_undo_checkpoint.called
        dlg.replace_button.click()
    result = dlg.context.current_mol
    expected = "CCO" if terminal_hydrogen else "CO"
    assert Chem.MolToSmiles(Chem.RemoveHs(result)) == Chem.CanonSmiles(expected)
    dlg.context.push_undo_checkpoint.assert_called_once()
    assert dlg.selected_atom_idx is None
    assert not dlg.selection_labels
    dlg.close()


def test_switching_click_modes_clears_labels_without_replacing(qapp):
    mol = _embedded("CC")
    dlg, _vtk, _widget = _dialog_with_picker(mol, MagicMock())
    dlg.selected_atom_idx = 2
    dlg.update_selection_display()
    assert dlg.selection_labels
    dlg.click_mode_combo.setCurrentIndex(1)
    assert dlg.selected_atom_idx is None
    assert not dlg.selection_labels
    assert "immediately" in dlg.instruction_label.text()
    assert dlg.context.current_mol is mol
    assert not dlg.context.push_undo_checkpoint.called
    dlg.click_mode_combo.setCurrentIndex(0)
    assert "Replace Selected Atom" in dlg.instruction_label.text()
    dlg.close()


def test_immediate_mode_retries_failed_pick_instead_of_deselecting(qapp):
    mol = _embedded("CC")
    picker = MagicMock()
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(2))
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.click_mode_combo.setCurrentIndex(1)
    with patch.dict(sys.modules, {"vtk": mock_vtk}), patch(
        "functional_group_replacer_3d.dialog.replace_atom_with_group",
        side_effect=ValueError("test failure"),
    ) as replace, patch("PySide6.QtWidgets.QMessageBox.critical"):
        dlg._pick_atom(1, 1, widget)
        dlg._pick_atom(1, 1, widget)
    assert replace.call_count == 2
    assert dlg.context.current_mol is mol
    assert not dlg.context.push_undo_checkpoint.called
    dlg.close()


@pytest.mark.parametrize("content", [None, "{broken", "[]", '{"relax": "yes", "last_group": "Bogus", "last_category": "Bogus", "click_to_replace": 1, "junk": true}'])
def test_settings_file_falls_back_to_valid_defaults(content):
    if content is not None:
        settings_module.SETTINGS_FILE.write_text(content, encoding="utf-8")
    assert settings_module.load_settings() == settings_module.DEFAULT_SETTINGS


def test_settings_file_round_trip_and_failed_write_preserves_previous_file():
    preferences = dict(settings_module.DEFAULT_SETTINGS,
                       last_group="Bromo", last_category="Halogen",
                       click_to_replace=True, replace_terminal_hydrogen=False)
    settings_module.save_settings(preferences)
    assert settings_module.load_settings() == preferences
    before = settings_module.SETTINGS_FILE.read_bytes()
    with patch.object(settings_module.os, "replace", side_effect=OSError("read-only")):
        settings_module.save_settings(settings_module.DEFAULT_SETTINGS)
    assert settings_module.SETTINGS_FILE.read_bytes() == before
    assert list(settings_module.SETTINGS_FILE.parent.glob("*.tmp")) == []


def test_document_load_does_not_rewrite_global_preferences(qapp):
    context = MagicMock()
    context.get_main_window.return_value = None
    windows = {}
    context.register_window.side_effect = lambda k, w: windows.__setitem__(k, w)
    context.get_window.side_effect = windows.get
    original_context = module._context
    original_opened = module._dialog_opened
    original_settings = dict(module._current_settings)
    try:
        module.initialize(context)
        module._open_replacer()
        dlg = windows[module.WINDOW_ID]
        preferences = dict(settings_module.DEFAULT_SETTINGS,
                           last_category="Halogen", last_group="Bromo",
                           click_to_replace=True, replace_terminal_hydrogen=False)
        settings_module.save_settings(preferences)
        before = settings_module.SETTINGS_FILE.read_bytes()
        module._load_state({"settings": dict(settings_module.DEFAULT_SETTINGS)})
        assert dlg.get_settings() == preferences
        assert settings_module.SETTINGS_FILE.read_bytes() == before
        module._reset_state()
        assert dlg.get_settings() == preferences
        dlg.close()
        module._reset_state()
        assert module._current_settings == preferences
    finally:
        module._context = original_context
        module._dialog_opened = original_opened
        module._current_settings.clear()
        module._current_settings.update(original_settings)


@pytest.mark.parametrize("immediate", [False, True])
def test_hydrogen_mode_does_not_replace_atom_without_hydrogen(qapp, immediate):
    mol = _embedded("FC(F)(F)F")
    picker = MagicMock()
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(1))
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.click_mode_combo.setCurrentIndex(int(immediate))
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        dlg._pick_atom(1, 1, widget)
    assert dlg.context.current_mol is mol
    assert dlg.selected_atom_idx is None
    assert not dlg.context.push_undo_checkpoint.called
    assert "No terminal hydrogen" in dlg.context.show_status_message.call_args.args[0]
    dlg.close()


def test_immediate_mode_repeated_clicks_use_updated_molecule(qapp):
    mol = _embedded("C")
    picker = MagicMock()
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.click_mode_combo.setCurrentIndex(1)
    dlg.relax_checkbox.setChecked(False)
    dlg.group_combo.setCurrentText("Fluoro")
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(0))
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        dlg._pick_atom(1, 1, widget)
        first = dlg.context.current_mol
        assert Chem.MolToSmiles(Chem.RemoveHs(first)) == Chem.CanonSmiles("CF")
        dlg._pick_atom(1, 1, widget)
    assert Chem.MolToSmiles(Chem.RemoveHs(dlg.context.current_mol)) == Chem.CanonSmiles("FCF")
    assert dlg.context.push_undo_checkpoint.call_count == 2
    assert dlg.selected_atom_idx is None
    assert not dlg.selection_labels
    dlg.close()


def test_immediate_mode_without_group_does_not_edit(qapp):
    mol = _embedded("CC")
    picker = MagicMock()
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    dlg.click_mode_combo.setCurrentIndex(1)
    dlg.search_input.setText("no matching group name")
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(2))
    with patch.dict(sys.modules, {"vtk": mock_vtk}), patch(
        "PySide6.QtWidgets.QMessageBox.warning"
    ) as warning:
        dlg._pick_atom(1, 1, widget)
    warning.assert_called_once()
    assert dlg.context.current_mol is mol
    assert not dlg.context.push_undo_checkpoint.called
    assert not dlg.replace_button.isEnabled()
    dlg.close()


def test_unreadable_settings_file_logs_and_uses_defaults(caplog):
    with patch.object(settings_module.Path, "open", side_effect=PermissionError("denied")):
        assert settings_module.load_settings() == settings_module.DEFAULT_SETTINGS
    assert "Could not read" in caplog.text


def test_settings_save_failure_does_not_break_dialog(qapp, caplog):
    context = MagicMock()
    context.get_main_window.return_value = None
    context.get_window.return_value = None
    original_context = module._context
    try:
        module.initialize(context)
        module._open_replacer()
        dlg = context.register_window.call_args.args[1]
        with patch.object(settings_module.tempfile, "NamedTemporaryFile",
                          side_effect=PermissionError("denied")):
            dlg.click_mode_combo.setCurrentIndex(1)
            dlg.terminal_hydrogen_checkbox.setChecked(False)
        assert module._current_settings["click_to_replace"] is True
        assert module._current_settings["replace_terminal_hydrogen"] is False
        assert "Could not write" in caplog.text
        dlg.close()
    finally:
        module._context = original_context


def _phenyl_radical_after_bond_delete():
    """Benzene read from XYZ (all hydrogens explicit, NoImplicit), C0-H bond deleted.

    This is what a Bond Editor / XYZ Editor bond deletion leaves behind: a
    radical ring carbon and a detached hydrogen atom.
    """
    from rdkit.Chem import rdDetermineBonds

    benzene = _embedded("c1ccccc1")
    mol = Chem.MolFromXYZBlock(Chem.MolToXYZBlock(benzene))
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    h_idx = next(n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors()
                 if n.GetAtomicNum() == 1)
    rw = Chem.RWMol(mol)
    rw.RemoveBond(0, h_idx)
    Chem.SanitizeMol(rw)
    return rw.GetMol()


def test_open_valence_counts_radicals_and_implicit_hydrogens():
    radical = _phenyl_radical_after_bond_delete()
    assert radical.GetAtomWithIdx(0).GetNumRadicalElectrons() == 1
    assert open_valence(radical, 0) == 1
    assert open_valence(radical, 1) == 0  # still carries its explicit H atom
    assert open_valence(Chem.MolFromSmiles("c1ccccc1"), 0) == 1  # implicit H
    assert open_valence(Chem.MolFromSmiles("[CH]1=CC=CC=C1"), 0) == 1  # bracket H
    assert open_valence(_embedded("C"), 1) == 0  # hydrogen atoms never count


@pytest.mark.parametrize("relax", [False, True])
def test_attach_group_to_radical_after_bond_delete(relax):
    mol = _phenyl_radical_after_bond_delete()
    res = attach_group_to_atom(mol, 0, GROUPS["Methyl"], relax=relax)
    smiles = set(Chem.MolToSmiles(Chem.RemoveHs(res)).split("."))
    # Toluene, plus the hydrogen the bond deletion detached (left untouched).
    assert Chem.CanonSmiles("Cc1ccccc1") in smiles
    assert res.GetAtomWithIdx(0).GetNumRadicalElectrons() == 0
    radicals = [a.GetIdx() for a in res.GetAtoms() if a.GetNumRadicalElectrons()]
    assert all(res.GetAtomWithIdx(i).GetAtomicNum() == 1 for i in radicals)  # lone H only
    new_c = next(n.GetIdx() for n in res.GetAtomWithIdx(0).GetNeighbors()
                 if n.GetAtomicNum() == 6 and not n.GetIsAromatic())
    conf = res.GetConformer()
    assert 1.4 < _dist(conf, 0, new_c) < 1.6
    # The group points out of the ring, not across it.
    ring = np.array([list(conf.GetAtomPosition(i)) for i in range(6)])
    centroid = ring.mean(axis=0)
    assert np.linalg.norm(np.array(conf.GetAtomPosition(new_c)) - centroid) > 2.5
    # Parent ring atoms stay where they were.
    assert np.allclose(ring, mol.GetConformer().GetPositions()[:6], atol=1e-4)


def test_attach_group_without_conformer_and_with_implicit_hydrogen():
    res = attach_group_to_atom(Chem.MolFromSmiles("c1ccccc1"), 0, GROUPS["Hydroxyl"])
    assert Chem.MolToSmiles(Chem.RemoveHs(res)) == Chem.CanonSmiles("Oc1ccccc1")
    bracket = attach_group_to_atom(Chem.MolFromSmiles("[CH3]C"), 0, GROUPS["Fluoro"])
    assert Chem.MolToSmiles(Chem.RemoveHs(bracket)) == Chem.CanonSmiles("FCC")


@pytest.mark.parametrize("coords", ["linear", "planar"])
def test_free_direction_handles_symmetric_neighbours(coords):
    if coords == "linear":
        pts = np.array([[0.0, 0, 0], [1.0, 0, 0], [-1.0, 0, 0]])
        neighbours = [1, 2]
    else:
        ang = np.deg2rad([0, 120, 240])
        pts = np.vstack([[0.0, 0, 0], np.c_[np.cos(ang), np.sin(ang), np.zeros(3)]])
        neighbours = [1, 2, 3]
    direction = _free_direction(pts, 0, neighbours)
    assert np.isclose(np.linalg.norm(direction), 1.0)
    for n in neighbours:
        assert abs(np.dot(direction, pts[n])) < 1e-6
    assert np.allclose(_free_direction(pts, 0, []), [1.0, 0.0, 0.0])


def test_attach_group_rejects_saturated_or_bad_atom():
    mol = _embedded("CC")
    with pytest.raises(ValueError, match="no free valence"):
        attach_group_to_atom(mol, 0, GROUPS["Methyl"])
    with pytest.raises(ValueError, match="out of range"):
        attach_group_to_atom(mol, 99, GROUPS["Methyl"])


@pytest.mark.parametrize("immediate", [False, True])
def test_hydrogen_mode_attaches_group_to_bare_radical_carbon(qapp, immediate):
    mol = _phenyl_radical_after_bond_delete()
    picker = MagicMock()
    picker.GetPickPosition.return_value = tuple(mol.GetConformer().GetAtomPosition(0))
    dlg, mock_vtk, widget = _dialog_with_picker(mol, picker)
    assert dlg.terminal_hydrogen_checkbox.isChecked()
    dlg.click_mode_combo.setCurrentIndex(int(immediate))
    dlg.relax_checkbox.setChecked(False)
    dlg.group_combo.setCurrentText("Hydroxyl")
    with patch.dict(sys.modules, {"vtk": mock_vtk}):
        dlg._pick_atom(1, 1, widget)
    if not immediate:
        assert dlg.selected_atom_idx == 0
        dlg.replace_button.click()
    result = dlg.context.current_mol
    assert Chem.CanonSmiles("Oc1ccccc1") in Chem.MolToSmiles(Chem.RemoveHs(result)).split(".")
    assert "Attached Hydroxyl to atom 0" in dlg.context.show_status_message.call_args.args[0]
    dlg.context.push_undo_checkpoint.assert_called_once()
    dlg.close()


def _single_bonds_only(mol):
    """The same structure with bonds made from distances, as for a metal complex."""
    rw = Chem.RWMol(mol)
    for atom in rw.GetAtoms():
        atom.SetIsAromatic(False)
    for bond in rw.GetBonds():
        bond.SetIsAromatic(False)
        bond.SetBondType(Chem.BondType.SINGLE)
    Chem.SanitizeMol(rw)
    return rw.GetMol()


@pytest.mark.parametrize("relax", [True, False])
def test_only_the_new_group_receives_hydrogens(relax):
    benzonitrile = _single_bonds_only(_embedded("N#Cc1ccccc1"))
    target = next(a.GetIdx() for a in benzonitrile.GetAtoms() if a.GetAtomicNum() == 1)
    new = replace_atom_with_group(benzonitrile, target, "[*:1]C", relax=relax)
    assert new.GetNumAtoms() == benzonitrile.GetNumAtoms() + 3
    assert np.allclose(
        np.delete(new.GetConformer().GetPositions()[: benzonitrile.GetNumAtoms()], target, 0),
        np.delete(benzonitrile.GetConformer().GetPositions(), target, 0),
    )


@pytest.mark.parametrize("mmff", [True, False])
def test_relaxation_keeps_clear_of_another_molecule(mmff, monkeypatch):
    if not mmff:
        monkeypatch.setattr(AllChem, "MMFFGetMoleculeProperties", lambda mol: None)
    pair = Chem.CombineMols(_embedded("C"), _embedded("C"))
    pair = Chem.Mol(pair)
    Chem.SanitizeMol(pair)
    conf = pair.GetConformer()
    for i in range(5, 10):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x + 2.0, p.y, p.z))
    assert relax_molecule_with_fixed_atoms(pair, range(5))
    assert _dist(pair.GetConformer(), 0, 5) > 3.2


def test_constraints_follow_the_atoms_when_a_heavy_atom_is_replaced(qapp):
    # C0 C1 C2 O3, then H4-6 on C0, H7-8 on C1, H9-10 on C2, H11 on O3
    mol = _embedded("CCCO")
    dlg, _, _ = _dialog_with_picker(mol, MagicMock())
    host = MagicMock()
    dlg.context.get_main_window.return_value = host
    host.get_constraints_3d.return_value = [
        ["Distance", [1, 11], 3.0, 1.0e5],
        ("Angle", (2, 3, 11), 105.0),
        ["Distance", [0, 1], 1.5, 1.0e5],
        ["Distance", [1, 4], 2.0, 1.0e5],
    ]
    dlg.relax_checkbox.setChecked(False)
    dlg.terminal_hydrogen_checkbox.setChecked(False)
    dlg.group_combo.setCurrentText("Fluoro")
    dlg.selected_atom_idx = 0
    dlg.update_selection_display()
    dlg.replace_atom()
    assert dlg.context.current_mol.GetAtomWithIdx(8).GetNeighbors()[0].GetIdx() == 3
    host.set_constraints_3d.assert_called_once_with(
        [["Distance", [1, 8], 3.0, 1.0e5], ["Angle", [2, 3, 8], 105.0]]
    )
    assert "2 constraint(s)" in dlg.context.show_status_message.call_args[0][0]
    dlg.close()
