# coot_commands/commands/help.py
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

"""The built-in ``help`` command."""

from __future__ import annotations

from coot_commands.registry import command


SELECTION_HELP = """\
Selections - describe atoms in plain English (full guide: doc/selections.md)

  select residues near the ligand          create selection called pocket with ...
  go to the selection                      refine Ramachandran outliers in chain A

Things     chain A   chains A and B   residues 40 to 50   A45   A40 to A50   A/45/CB   /1/A/45
           histidines   HIS residues   CA atoms   sulfur atoms   zinc
           protein   nucleic acid   ligands   waters   ions   hydrogens   main chain   side chains
           helices   strands   loops   N-terminus   C-terminus   alternate conformations
           this residue   residues on screen   model 1   the selection   pocket (a name)
Values     B-factor above 60   occupancy below 1   B-factor between 20 and 40
Validation Ramachandran outliers   rotamer outliers   clashes   poorly fitting residues
           residues with missing atoms
Joining    A45 and A50          same kind: both
           chain A side chains  different kinds: narrows ('and' is optional)
           ligands or ions, A45, A50              adds
           everything except waters and ions      removes (also 'without', 'but not')
           chain A and (helices or ligands)       groups
Nearby     residues near the ligand               whole residues within 5 A, ligand excluded
           waters within 3.5 A of A45             within includes A45 itself
           chains containing HEM   side chains of residues 40 to 50
           Start with 'residues' or 'chains' to get whole residues or chains.
Commands   select / create selection called X with / name this selection X
           add ... to X / remove ... from X / grow X by 3 A / invert the selection
           what is selected / list selections / deselect X / clear selections
           go to / colour X red / show X as sticks / hide / refine / delete / save X as x.pdb
Mouse      Ctrl-click toggles a residue, Ctrl-Shift-drag adds a box, Escape clears"""


@command(r"(?:help (?:with |on )?selections?|selection (?:help|syntax)|how do (?:i|you) select(?: things| atoms)?)\??$",
         examples=["help selections"],
         category="Help")
def selection_help() -> str:
    """Show how to describe atoms in selections."""
    return SELECTION_HELP


@command(r"(?:help|commands|what can i do)\??",
         examples=["help"],
         category="Help")
def show_help() -> str:
    """List the available commands, grouped by category."""
    # Imported lazily to avoid an import cycle during command auto-discovery.
    from coot_commands.docs import commands_by_category

    lines = ["Available commands (type any of the examples):", ""]
    for category, cmds in commands_by_category().items():
        lines.append(f"{category}:")
        for cmd in cmds:
            example = cmd.examples[0] if cmd.examples else cmd.name
            summary = cmd.help_text or ""
            lines.append(f"  {example:<26} {summary}")
        lines.append("")
    return "\n".join(lines).rstrip()
