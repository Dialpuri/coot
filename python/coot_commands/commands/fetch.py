# coot_commands/commands/fetch.py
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

"""Commands that fetch structures from online databases."""

from __future__ import annotations

from typing import Any, Optional

from coot_commands.registry import command
from coot_commands.types import ArgType, CommandError

try:
    import coot
except ImportError:
    coot = None

CATEGORY = "Files & models"


def _get_ebi() -> Any:
    """Import the get_ebi helper module, or raise a readable error."""
    try:
        import get_ebi
        return get_ebi
    except ImportError as e:
        raise CommandError(f"fetch is unavailable ({e})")


def _report(code: str, result: Any, what: str) -> str:
    """Turn a get_ebi return value into a user message.

    The helpers return a molecule number, a list of molecule numbers, or
    ``False`` on failure.
    """
    code = code.upper()
    if result is False or result is None:
        return f"Could not fetch {code} ({what})"
    if isinstance(result, (list, tuple)):
        loaded = [m for m in result if isinstance(m, int) and m >= 0]
        return f"Fetched {code} ({what}) into molecules {loaded}"
    if isinstance(result, int) and result >= 0:
        return f"Fetched {code} ({what}) as model {result}"
    return f"Fetched {code} ({what})"


@command(template="fetch {code=\\w{4,}} [from] pdb-redo",
         examples=["fetch 1abc from pdb-redo"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         notes="Fetches the re-refined model and maps from PDB-REDO.")
def fetch_pdb_redo(code: str) -> str:
    """Fetch a re-refined model and maps from PDB-REDO."""
    result = _get_ebi().get_pdb_redo(code.lower())
    return _report(code, result, "PDB-REDO")


@command(template="fetch [pdb] {code=\\w{4,}} and map",
         examples=["fetch 1abc and map"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         synonyms={"and": ["with", "+"], "map": ["maps"]},
         notes="Fetches coordinates and the 2Fo-Fc / Fo-Fc maps from the "
               "Electron Density Server (EDS).")
def fetch_pdb_and_map(code: str) -> str:
    """Fetch coordinates and maps (via EDS)."""
    result = _get_ebi().get_eds_pdb_and_mtz(code.lower())
    return _report(code, result, "PDB + map")


@command(template="fetch [pdb] {code=\\w{4,}}",
         examples=["fetch 1abc", "fetch pdb 4hhb"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         notes="Fetches coordinates from the PDBe. Add \"and map\" to also "
               "fetch maps, or \"from pdb-redo\" for the re-refined version.")
def fetch_pdb(code: str) -> str:
    """Fetch coordinates from the PDBe."""
    result = _get_ebi().get_ebi_pdb(code.lower())
    return _report(code, result, "PDB")


@command(template="fetch [monomer] {code=\\w{3}}",
         examples=["fetch 3GP", "fetch monomer ATP"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         synonyms={"monomer": ["ligand"]},
         notes="Fetches a monomer (by 3-letter code) from the CCD dictionary. "
               "Four-or-more character codes are treated as PDB accessions.")
def fetch_monomer(code: str) -> str:
    """Fetch a monomer from the CCD dictionary."""
    return _report(code, coot.get_monomer(code.upper()), "monomer")
