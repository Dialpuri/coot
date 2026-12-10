# coot_commands/commands/selection.py
#
# Copyright 2026 Jordan Dialpuri, Medical Research Council Laboratory of Molecular Biology
#
# This file is part of Coot
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published
# by the Free Software Foundation; either version 3 of the License, or (at
# your option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.

"""Named atom selections: PyMOL-style algebra mixed with CIDs.

Registered after every other command module, so these broad patterns only
see text no other command claimed; a handler raises NoMatch when its target
is not a selection.
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

from coot_commands import focus
from coot_commands.registry import command
from coot_commands.types import (ArgType, CommandError, NoMatch, _require_coot,
                                 resolve_colour, resolve_selection,
                                 selection_names)

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Selections"

SELECTION_NOTE = ("A selection is a name made with 'create selection', or a description such as "
                  "'residues near the ligand', 'chain A side chains', 'A45 and A50', "
                  "'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like "
                  "'//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).")

_PICK_MODES = {"atom": 0, "residue": 1, "chain": 2}

_STICK_STYLES = {"sticks": 1, "ball and stick": 2}

_MESH_STYLES = {"ribbon": "Ribbon", "cartoon": "Ribbon", "surface": "MolecularSurface"}

_PALETTE: List[Tuple[float, float, float]] = []


def _counts(sel: str) -> Tuple[int, int, List[int]]:
    c = _require_coot()
    specs = c.selection_residue_specs_py(sel) or {}
    n_residues = sum(len(v) for v in specs.values())
    return c.count_atoms_in_selection(sel), n_residues, sorted(specs)


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" + ("" if n == 1 else "s")


def _summary(sel: str) -> str:
    n_atoms, n_residues, models = _counts(sel)
    if n_atoms <= 0:
        return "no atoms"
    where = ("model " if len(models) == 1 else "models ") + ", ".join(str(m) for m in models)
    return f"{_plural(n_atoms, 'atom')} ({_plural(n_residues, 'residue')}) in {where}"


def _cids(sel: str) -> Dict[int, List[str]]:
    return {int(imol): list(cids) for imol, cids in (_require_coot().selection_cids_py(sel) or {}).items()}


def _residue_specs(sel: str) -> Dict[int, list]:
    return {int(imol): list(specs) for imol, specs in (_require_coot().selection_residue_specs_py(sel) or {}).items()}


SELECTION_LANGUAGE_NOTE = (
    "Things: everything, chain A, chains A and B, residues 40 to 50, A40 to A50, A45, histidines, "
    "HIS residues, CA atoms, sulfur atoms, protein, nucleic acid, ligands, waters, ions, hydrogens, "
    "main chain, side chains, helices, strands, loops, N-terminus, C-terminus, alternate "
    "conformations, this residue, residues on screen, Ramachandran outliers, rotamer outliers, "
    "clashes, poorly fitting residues, missing atoms, B-factor above 60, occupancy below 1, model 1. "
    "Joining: 'and' between things of the same kind lists them (A45 and A50 is both residues), "
    "otherwise it narrows (chain A and side chains); 'or' and commas add; 'except', 'without' and "
    "'but not' remove; brackets group. Nearby: 'residues near X' (within 5 Å, X excluded), "
    "'residues within 4 Å of X', 'chains containing HEM', 'side chains of residues 40 to 50'. "
    "Starting with 'residues' or 'chains' gives whole residues or chains. ")


def _store(name: str, expression: str) -> None:
    c = _require_coot()
    if c.select_atoms(name, expression) < 0:
        raise CommandError(f"Couldn't select {expression!r}: {c.selection_last_error()}")


@command(r"select (?P<expression>.+)",
         examples=["select residues near the ligand", "select chain A side chains",
                   "select Ramachandran outliers in chain B"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION},
         notes="Replaces the current unnamed selection (sele) and highlights it. Use 'create "
               "selection called NAME with ...' to keep a selection under a name. "
               + SELECTION_LANGUAGE_NOTE + SELECTION_NOTE)
def select(expression: str) -> str:
    """Select atoms and highlight them."""
    _store("sele", expression)
    return f"Selected {_summary('sele')}"


@command(r"(?:create|make) (?:a )?(?:new )?selection (?:called|named) (?P<name>\S+) "
         r"(?:with|from|containing|of) (?P<expression>.+)",
         examples=["create selection called site with residues near the ligand",
                   "make a selection called pocket from A40 to A50 and the ligand"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION},
         notes="Stores the atoms under the name, makes it the current selection and highlights it. "
               "The name can then be used wherever a selection is accepted. "
               + SELECTION_LANGUAGE_NOTE + SELECTION_NOTE)
def create_selection(name: str, expression: str) -> str:
    """Create a named selection."""
    _store(name, expression)
    return f"Created selection {name}: {_summary(name)}"


def _target(name: Optional[str]) -> str:
    target = name or _require_coot().current_selection()
    if target not in selection_names():
        if name:
            raise NoMatch(f"no selection called {name}")
        raise CommandError("Nothing is selected")
    return target


def _changed(n: int, target: str) -> str:
    if n < 0:
        raise CommandError(f"Couldn't change {target}: {_require_coot().selection_last_error()}")
    return f"{target} now has {_summary(target)}"


@command(r"(?:name|call) (?:this|the|current) selection (?P<name>\S+)$",
         examples=["name this selection pocket"],
         category=CATEGORY,
         notes="Keeps the current selection (for example one picked with Ctrl-click) under a name.")
def name_selection(name: str) -> str:
    """Give the current selection a name."""
    c = _require_coot()
    current = _target(None)
    if c.copy_selection(current, name) < 0:
        raise CommandError(f"Couldn't name the selection {name}: {c.selection_last_error()}")
    return f"Named the selection {name}: {_summary(name)}"


@command(r"add (?P<expression>.+) to (?:the )?(?:selection$|(?:selection )?(?P<name>\S+)$)",
         examples=["add A50 to the selection", "add waters near the ligand to pocket"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION, "name": ArgType.SELECTION},
         notes="With 'the selection', adds to the current selection. " + SELECTION_NOTE)
def add_to_selection(expression: str, name: Optional[str] = None) -> str:
    """Add atoms to a selection."""
    target = name or _require_coot().current_selection()
    if name and name not in selection_names():
        raise NoMatch(f"no selection called {name}")
    return _changed(_require_coot().add_to_selection(target, expression), target)


@command(r"(?:remove|take) (?P<expression>.+?) (?:from|out of) (?:the )?(?:selection$|(?:selection )?(?P<name>\S+)$)",
         examples=["remove A50 from the selection", "remove hydrogens from pocket"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION, "name": ArgType.SELECTION},
         notes="Only changes the selection; the atoms stay in the model. " + SELECTION_NOTE)
def remove_from_selection(expression: str, name: Optional[str] = None) -> str:
    """Remove atoms from a selection."""
    target = _target(name)
    return _changed(_require_coot().remove_from_selection(target, expression), target)


@command(r"(?:grow|expand|extend) (?:(?:the )?selection|(?P<name>\S+)) by (?P<distance>\d+(?:\.\d+)?) ?"
         r"(?:Å|a|angstroms?)?$",
         examples=["grow the selection by 3 Å", "grow pocket by 2"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION},
         notes="Adds every residue with an atom within the distance of the selection.")
def grow_selection(distance: str, name: Optional[str] = None) -> str:
    """Grow a selection by whole residues within a distance."""
    target = _target(name)
    return _changed(_require_coot().grow_selection(target, float(distance)), target)


@command(r"invert (?:(?:the )?selection|(?P<name>\S+))$",
         examples=["invert the selection", "invert pocket"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION})
def invert_selection(name: Optional[str] = None) -> str:
    """Select everything that isn't selected, and nothing that is."""
    target = _target(name)
    return _changed(_require_coot().invert_selection(target), target)


@command(r"(?:deselect|forget(?: selection)?|clear (?:the )?selection)(?: (?P<name>\S+))?$",
         examples=["deselect site", "clear the selection"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION},
         notes="With no name, forgets the current selection. The atoms are not changed.")
def deselect(name: Optional[str] = None) -> str:
    """Forget a named selection."""
    c = _require_coot()
    name = name or c.current_selection()
    if name not in selection_names():
        raise CommandError(f"No selection called {name}")
    c.deselect(name)
    return f"Forgot selection {name}"


@command(r"clear (?:all )?selections$|clear all selection$",
         examples=["clear selections"],
         category=CATEGORY)
def clear_selections() -> str:
    """Forget every named selection."""
    _require_coot().clear_all_selections()
    return "Cleared all selections"


@command(r"(?:list|show) (?:all )?selections$",
         examples=["list selections"],
         category=CATEGORY)
def list_selections() -> str:
    """List the named selections."""
    c = _require_coot()
    names = selection_names()
    if not names:
        return "No selections"
    current = c.current_selection()
    lines = []
    for name in names:
        expression = c.selection_expression_py(name) or "picked with the mouse"
        marker = "*" if name == current else " "
        lines.append(f"{marker} {name}: {_summary(name)} - {expression}")
    return "\n".join(lines)


@command(r"set (?:selection|pick|click) mode(?: to| =)? (?P<mode>atoms?|residues?|chains?)$",
         examples=["set selection mode residues", "set selection mode atoms"],
         category=CATEGORY,
         arg_types={"mode": ("atoms", "residues", "chains")},
         notes="What a Ctrl-click in the graphics adds to or removes from the current selection.")
def set_selection_mode(mode: str) -> str:
    """Choose whether a Ctrl-click selects atoms, residues or chains."""
    key = mode.rstrip("s")
    _require_coot().set_selection_pick_mode(_PICK_MODES[key])
    return f"Ctrl-click now selects {key}s"


_AMINO_ACIDS = frozenset("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET MSE PHE PRO SER THR TRP "
                         "TYR VAL".split())
_NUCLEOTIDES = frozenset("A C G U DA DC DG DT".split())
_WATERS = frozenset(("HOH", "WAT", "DOD"))
_IONS = frozenset("ZN MG CA NA K CL MN FE CU NI CO CD HG IOD BR".split())


def _ranges(residues: List[Tuple[str, int]]) -> str:
    runs: List[List] = []
    for chain, resno in residues:
        if runs and runs[-1][0] == chain and resno == runs[-1][2] + 1:
            runs[-1][2] = resno
        else:
            runs.append([chain, resno, resno])
    return ", ".join(f"{chain}/{lo}" if lo == hi else f"{chain}/{lo}-{hi}" for chain, lo, hi in runs)


def _describe(sel: str, label: str) -> str:
    c = _require_coot()
    lines = [f"{label}: {_summary(sel)}"]
    by_model = _residue_specs(sel)
    for imol, specs in sorted(by_model.items()):
        groups: Dict[str, list] = {"protein": [], "nucleic acid": [], "ligands": [], "ions": [], "waters": []}
        for chain, resno, ins in specs:
            name = c.residue_name(imol, chain, resno, ins) or ""
            group = ("protein" if name in _AMINO_ACIDS else "nucleic acid" if name in _NUCLEOTIDES
                     else "waters" if name in _WATERS else "ions" if name in _IONS else "ligands")
            groups[group].append((chain, resno, name))
        prefix = f"  model {imol} " if len(by_model) > 1 else "  "
        for group, members in groups.items():
            if not members:
                continue
            if group in ("protein", "nucleic acid"):
                detail = _ranges([(chain, resno) for chain, resno, _ in members])
                lines.append(f"{prefix}{group}: {_plural(len(members), 'residue')} - {detail}")
            elif group == "waters":
                lines.append(f"{prefix}{_plural(len(members), 'water')}")
            else:
                detail = ", ".join(f"{name} {chain}/{resno}" for chain, resno, name in members[:10])
                more = f" and {len(members) - 10} more" if len(members) > 10 else ""
                lines.append(f"{prefix}{group}: {detail}{more}")
    return "\n".join(lines)


@command(r"what(?:'s| is) selected\??$",
         examples=["what is selected"],
         category=CATEGORY)
def what_is_selected() -> str:
    """Describe the current selection in words."""
    target = _target(None)
    return _describe(target, target)


@command(r"(?:describe|count|what(?:'s| is) in) (?:selection )?(?P<sel>.+?)\??$",
         examples=["describe pocket", "what is in pocket", "count waters near the ligand"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes=SELECTION_NOTE)
def describe_selection(sel: str) -> str:
    """Describe what a selection contains."""
    resolve_selection(sel)
    return _describe(sel, sel)


@command(r"(?:zoom (?:to|on)|zoom|centre on|center on|go to|goto|show me) (?:selection )?(?P<sel>.+)",
         examples=["zoom to pocket", "centre on residues near the ligand"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes=SELECTION_NOTE)
def zoom_selection(sel: str) -> str:
    """Centre on a selection and zoom to fit it."""
    resolve_selection(sel)
    c = _require_coot()
    x, y, z, extent = c.selection_centre_and_extent_py(sel)
    c.set_rotation_centre(x, y, z)
    c.set_zoom(focus.zoom_for_extent(extent, focus.PADDING_SPAN))
    c.graphics_draw()
    return f"Centred on {sel}"


@command(r"colou?r (?:selection )?(?P<sel>.+) (?P<colour>[A-Za-z]+)$",
         examples=["colour pocket red", "colour chain B side chains orange"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION, "colour": ArgType.COLOUR},
         notes="Switches the model to user-defined colours. " + SELECTION_NOTE)
def colour_selection(sel: str, colour: str) -> str:
    """Colour the atoms of a selection."""
    resolve_selection(sel)
    c = _require_coot()
    rgb = resolve_colour(colour)
    if rgb not in _PALETTE:
        _PALETTE.append(rgb)
    index = _PALETTE.index(rgb)
    c.set_user_defined_colours_py([(i, list(col)) for i, col in enumerate(_PALETTE)])
    for imol, cids in _cids(sel).items():
        c.set_user_defined_atom_colour_by_selection_py(imol, [(cid, index) for cid in cids])
        c.graphics_to_user_defined_atom_colours_all_atoms_representation(imol)
    return f"Coloured {sel} {colour}"


_STYLE = r"sticks|ball and stick|ball-and-stick|ribbons?|cartoons?|surface"


@command(r"show (?P<sel>.+?) as (?:a )?(?P<style>" + _STYLE + r")$|"
         r"show (?P<style2>" + _STYLE + r") (?:for |of |on )?(?P<sel2>.+)",
         examples=["show the ligand as sticks", "show chain A as ribbon", "show pocket as a surface"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION, "style": ("sticks", "ribbon", "surface", "ball and stick")},
         notes=SELECTION_NOTE)
def show_representation(sel: Optional[str] = None, style: Optional[str] = None,
                        style2: Optional[str] = None, sel2: Optional[str] = None) -> str:
    """Draw a selection as sticks, ball and stick, ribbon or surface."""
    sel = sel or sel2
    style = (style or style2).replace("-", " ")
    resolve_selection(sel)
    c = _require_coot()
    style = style.rstrip("s") if style.endswith(("ribbons", "cartoons")) else style
    for imol, cids in _cids(sel).items():
        for cid in cids:
            if style in _STICK_STYLES:
                c.additional_representation_by_string(imol, cid, _STICK_STYLES[style], 1, 8.0, 1)
            else:
                c.add_molecular_representation_py(imol, cid, "colorRampChainsScheme", _MESH_STYLES[style], 2)
    c.graphics_draw()
    return f"Showing {style} for {sel}"


@command(r"hide (?:selection )?(?P<sel>.+)",
         examples=["hide waters", "hide hydrogens in chain A"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Stops drawing the selected atoms; 'show' with the same selection brings back "
               "every hidden atom of those models. " + SELECTION_NOTE)
def hide_selection(sel: str) -> str:
    """Hide the atoms of a selection."""
    resolve_selection(sel)
    c = _require_coot()
    for imol, cids in _cids(sel).items():
        c.add_to_non_drawn_bonds(imol, "||".join(cids))
    c.graphics_draw()
    return f"Hid {sel}"


@command(r"show (?:selection )?(?P<sel>.+)",
         examples=["show hydrogens"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Draws again every hidden atom of the models in the selection. " + SELECTION_NOTE)
def show_selection(sel: str) -> str:
    """Show hidden atoms again."""
    resolve_selection(sel)
    c = _require_coot()
    models = sorted(_cids(sel))
    for imol in models:
        c.clear_non_drawn_bonds(imol)
    c.graphics_draw()
    return "Showing all atoms of " + ", ".join(f"model {imol}" for imol in models)


def _refine_or_regularize(sel: str, refine: bool) -> str:
    resolve_selection(sel)
    c = _require_coot()
    if refine and c.imol_refinement_map() < 0:
        raise CommandError("no map set for refinement - open a map first")
    replacement_state = c.refinement_immediate_replacement_state()
    c.set_refinement_immediate_replacement(1)
    n = 0
    try:
        for imol, specs in _residue_specs(sel).items():
            if refine:
                c.refine_residues_py(imol, specs)
            else:
                c.regularize_residues_py(imol, specs)
            c.accept_regularizement()
            n += len(specs)
    finally:
        if replacement_state == 0:
            c.set_refinement_immediate_replacement(0)
    return f"{'Refined' if refine else 'Regularized'} {_plural(n, 'residue')} in {sel}"


@command(r"(?:real space refine|refine) (?:selection )?(?P<sel>.+)",
         examples=["refine pocket", "refine Ramachandran outliers near the ligand"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Refines every residue with an atom in the selection. " + SELECTION_NOTE)
def refine_selection(sel: str) -> str:
    """Real-space refine the residues of a selection."""
    return _refine_or_regularize(sel, True)


@command(r"(?:regularize|regularise) (?:selection )?(?P<sel>.+)",
         examples=["regularize pocket"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Regularizes every residue with an atom in the selection. " + SELECTION_NOTE)
def regularize_selection(sel: str) -> str:
    """Regularize the residues of a selection."""
    return _refine_or_regularize(sel, False)


@command(r"(?:delete|remove) (?:selection )?(?P<sel>.+)",
         examples=["delete pocket", "delete waters within 2 Å of the ligand"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Deletes the selected atoms from the model (undo brings them back); whole residues "
               "are deleted as residues. Use 'deselect' to forget a selection instead. "
               + SELECTION_NOTE)
def delete_selection(sel: str) -> str:
    """Delete the atoms of a selection from the model."""
    resolve_selection(sel)
    c = _require_coot()
    atoms = {int(imol): list(specs) for imol, specs in (c.selection_atom_specs_py(sel) or {}).items()}
    n_atoms = 0
    for imol, specs in atoms.items():
        by_residue: Dict[tuple, list] = {}
        for spec in specs:
            by_residue.setdefault((spec[0], spec[1], spec[2]), []).append(spec)
        whole = []
        for (chain, resno, ins), residue_atoms in by_residue.items():
            info = c.residue_info_py(imol, chain, resno, ins) or []
            if len(residue_atoms) >= len(info):
                whole.append([chain, resno, ins])
            else:
                for spec in residue_atoms:
                    c.delete_atom(imol, chain, resno, ins, spec[3], spec[4])
        if whole:
            c.delete_residues_py(imol, whole)
        n_atoms += len(specs)
    if sel in selection_names():
        c.deselect(sel)
    return f"Deleted {_plural(n_atoms, 'atom')} in {sel} (undo to restore)"


@command(r"(?:copy|extract) (?:selection )?(?P<sel>.+?) (?:to|into|as) (?:a )?new (?:model|molecule)$",
         examples=["copy pocket to a new model"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes=SELECTION_NOTE)
def copy_selection(sel: str) -> str:
    """Copy a selection into a new model."""
    resolve_selection(sel)
    c = _require_coot()
    made = [c.new_molecule_by_atom_selection(imol, "||".join(cids)) for imol, cids in _cids(sel).items()]
    return "Copied " + sel + " to " + ", ".join(f"model {imol}" for imol in made if imol >= 0)


@command(r"(?:save|write) (?P<sel>.+?) (?:as|to) (?P<path>\S+\.(?:pdb|ent|cif|mmcif))$",
         examples=["save pocket as pocket.pdb", "save chain A side chains to sidechains.cif"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION, "path": ArgType.PATH},
         notes="Writes PDB or mmCIF by the file extension. The selection must be in one model. "
               + SELECTION_NOTE)
def save_selection(sel: str, path: str) -> str:
    """Save the atoms of a selection to a coordinates file."""
    resolve_selection(sel)
    c = _require_coot()
    full_path = os.path.expanduser(path)
    n = c.write_selection_to_file(sel, full_path)
    if n < 0:
        raise CommandError(f"Couldn't save {sel}: {c.selection_last_error()}")
    return f"Saved {_plural(n, 'atom')} of {sel} to {full_path}"
