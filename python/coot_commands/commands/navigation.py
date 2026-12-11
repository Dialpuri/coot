# coot_commands/commands/navigation.py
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

"""Commands that move the view centre around the structure."""

from __future__ import annotations

from typing import Optional

from coot_commands.registry import command
from coot_commands.types import ArgType

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Go to"


def _step_residue(direction: str) -> str:
    """Centre on the residue next to the active one, in *direction*.

    ``direction`` is "next" or "previous".
    """
    if coot is None:
        return f"Stepped to the {direction} residue"
    active = coot.active_residue_py()
    if not active:
        return "No active residue - centre on a model first"
    imol, chain, resno, ins_code, atom_name = active[:5]
    coot.set_go_to_atom_molecule(imol)
    finder = (coot.goto_next_atom_maybe_py if direction == "next"
              else coot.goto_prev_atom_maybe_py)
    nxt = finder(chain, resno, ins_code, atom_name)
    if not nxt:
        return f"No {direction} residue"
    n_chain, n_resno, _n_ins, n_atom = nxt
    coot.set_go_to_atom_chain_residue_atom_name(n_chain, n_resno, n_atom)
    return f"Centred on {n_chain}/{n_resno} of model {imol}"


@command(template="[go to] next [residue]",
         synonyms={"next": ["forward"], "residue": ["res"], "go to": ["goto"]},
         examples=["next residue", "next"],
         category=CATEGORY,
         notes="Centres on the next residue after the active one (like the "
               "space bar). The active residue is the one at the centre of "
               "the screen.")
def next_residue(**_: Optional[str]) -> str:
    """Centre on the next residue."""
    return _step_residue("next")


@command(template="[go to] previous [residue]",
         synonyms={"previous": ["prev", "back"], "residue": ["res"], "go to": ["goto"]},
         examples=["previous residue", "previous"],
         category=CATEGORY,
         notes="Centres on the residue before the active one (like "
               "shift-space). The active residue is the one at the centre of "
               "the screen.")
def previous_residue(**_: Optional[str]) -> str:
    """Centre on the previous residue."""
    return _step_residue("previous")


@command(template="centre at {x} {y} {z}",
         examples=["centre at 12.0 4.5 -3.2"],
         arg_types={"x": ArgType.NUMBER, "y": ArgType.NUMBER, "z": ArgType.NUMBER},
         category=CATEGORY,
         notes="Centres the view on the given orthogonal coordinates.")
def centre_at_xyz(x: str, y: str, z: str) -> str:
    """Centre the view on an x, y, z position."""
    from coot_commands.types import as_float
    xf, yf, zf = (as_float(v, "coordinate") for v in (x, y, z))
    if coot is not None:
        coot.set_rotation_centre(xf, yf, zf)
    return f"Centred at ({xf:g}, {yf:g}, {zf:g})"
