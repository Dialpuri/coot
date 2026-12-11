# coot_commands/commands/validation.py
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

"""Validation commands that summarise model outliers as text."""

from __future__ import annotations

from typing import Optional

from coot_commands.registry import command
from coot_commands.types import (resolve_model, resolve_map, as_float, as_int,
                                 first_difference_map, loaded_maps, ArgType,
                                 CommandError, ACTIVE_MODEL_NOTE, ACTIVE_MAP_NOTE)

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Check"

# Coordinates of the blobs found by the most recent "find blobs" command,
# largest first; index 0 is blob 1.
_last_blobs: list[tuple[float, float, float]] = []
_last_blob_volumes: list[float] = []
_blobs_searched = False

# The clashes found by the most recent "check clashes", largest first, as
# (model, atom-1 spec, atom-2 spec).
_last_clashes: list = []


def _rama_improbables(imol: int) -> list:
    """Residues with Ramachandran probability below 0.02.

    Each entry of ``all_molecule_ramachandran_score_py(imol)[5]`` is
    ``[[phi, psi], residue_spec, score, [prev, this, next names]]``.
    """
    try:
        rs = coot.all_molecule_ramachandran_score_py(imol)
        scored = rs[5]
        return [item for item in scored
                if isinstance(item, (list, tuple)) and len(item) >= 3
                and item[2] < 0.02]
    except Exception:
        return []


def _rama_spec(item) -> str:
    """``A/45 GLY`` for one Ramachandran entry - the residue and its type."""
    from coot_commands.scoring import format_residue_spec
    spec = format_residue_spec(item[1])
    names = item[3] if len(item) > 3 else None
    if isinstance(names, (list, tuple)) and len(names) > 1:
        return f"{spec} {str(names[1]).strip()}"
    return spec


def _atom_overlaps(imol: int) -> list:
    """Atom overlaps with a clash volume above 2.0 A^3."""
    from coot_commands.scoring import atom_overlaps
    return [o for o in atom_overlaps(imol)
            if o.get("overlap-volume", 0) > 2.0]


def _as_list(value) -> list:
    """Coerce a maybe-list binding result to a list."""
    return list(value) if isinstance(value, (list, tuple)) else []


def _remember_clashes(imol: int, overlaps: list) -> None:
    """Record *overlaps* largest-first so 'go to clash N' can frame one.

    Every command that computes atom overlaps calls this, not just
    ``check_clashes``: the overlap calculation is the most expensive thing in
    this module.
    """
    global _last_clashes, _last_clash_labels
    worst_first = sorted(overlaps, key=lambda o: o.get("overlap-volume", 0), reverse=True)
    _last_clashes = [(imol, o.get("atom-1-spec"), o.get("atom-2-spec")) for o in worst_first]
    _last_clash_labels = [_clash_detail([o], 1) for o in worst_first]


_last_clash_labels: list[str] = []


class _Numbered:
    """Tab completion for 'go to blob N' / 'go to clash N': the numbers found last time."""

    def __init__(self, labels, missing, none_found: str = ""):
        self._labels = labels
        self.missing = missing
        self.none_found = none_found

    def candidates(self) -> list[str]:
        return [str(i) for i in range(1, len(self._labels()) + 1)]

    def label(self, value: str) -> str:
        labels = self._labels()
        i = int(value)
        return f"{value} ({labels[i - 1]})" if 1 <= i <= len(labels) else value

    def describe(self) -> str:
        n = len(self._labels())
        if n:
            return f"a number from 1 to {n}"
        missing = self.missing() if callable(self.missing) else self.missing
        return missing or self.none_found


BLOB_NUMBER = _Numbered(
    lambda: [f"{v:.1f} A^3 at ({x:.1f}, {y:.1f}, {z:.1f})"
             for (x, y, z), v in zip(_last_blobs, _last_blob_volumes)],
    lambda: "a blob number - run 'find blobs' first" if not _blobs_searched else "",
    "a blob, but the last 'find blobs' found none - try a lower cut-off, e.g. 'find blobs above 2 sigma'")
CLASH_NUMBER = _Numbered(lambda: _last_clash_labels, "a clash number - run 'check clashes' first")


_GO_TO_CLASH_HINT = "Use 'go to clash 1' to look at the worst one"


def _clash_detail(overlaps: list, n: int) -> str:
    """The *n* largest overlaps as ``A/45 CB - A/88 OD1 (7.5 A^3)``."""
    from coot_commands.scoring import format_atom_spec
    worst = sorted(overlaps, key=lambda o: o.get("overlap-volume", 0),
                   reverse=True)[:n]
    return "; ".join(
        f"{format_atom_spec(o.get('atom-1-spec'))} - "
        f"{format_atom_spec(o.get('atom-2-spec'))} "
        f"({o.get('overlap-volume', 0):.1f} A^3)" for o in worst)


def _c_beta_detail(c_beta: list, n: int) -> str:
    """The first *n* C-beta deviations as ``A/45 (0.31 A)``.

    Each entry is ``[residue_spec, {alt_conf: distance}]``; where a residue has
    alternate conformations we report its largest deviation.
    """
    from coot_commands.scoring import format_residue_spec
    out = []
    for entry in c_beta[:n]:
        if not isinstance(entry, (list, tuple)) or not entry:
            continue
        spec = format_residue_spec(entry[0])
        distances = entry[1] if len(entry) > 1 else None
        if isinstance(distances, dict) and distances:
            try:
                out.append(f"{spec} ({max(distances.values()):.2f} A)")
                continue
            except (TypeError, ValueError):
                pass
        out.append(spec)
    return ", ".join(out)


def _chiral_detail(chirals: list, n: int) -> str:
    """The first *n* chiral-volume errors as atom names, ``A/45 CB``."""
    from coot_commands.scoring import format_atom_spec
    return ", ".join(format_atom_spec(spec) for spec in chirals[:n])


@command(template="validate anomalies [[of|in|for] model {model}]",
         synonyms={"validate": ["check", "find"], "anomalies": ["outliers"]},
         examples=["validate anomalies", "validate anomalies of model 1"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Summarises geometry outliers - Ramachandran improbables, "
               "atom overlaps (clashes), C-beta deviations and chiral volume "
               "errors - as text. " + ACTIVE_MODEL_NOTE)
def validate_anomalies(model: Optional[str] = None) -> str:
    """Summarise model outliers (Ramachandran, clashes, C-beta, chirals)."""
    imol = resolve_model(model)
    if coot is None:
        return f"Validated model {imol}"

    rama = _rama_improbables(imol)
    overlaps = _atom_overlaps(imol)
    _remember_clashes(imol, overlaps)
    c_beta = _as_list(coot.c_beta_deviations_py(imol)) \
        if hasattr(coot, "c_beta_deviations_py") else []
    chirals = _as_list(coot.chiral_volume_errors_py(imol)) \
        if hasattr(coot, "chiral_volume_errors_py") else []

    total = len(rama) + len(overlaps) + len(c_beta) + len(chirals)
    if total == 0:
        return f"No outliers found in model {imol}"

    parts = [f"Model {imol}: {total} outlier(s) - "
             f"{len(rama)} Ramachandran, {len(overlaps)} clash(es), "
             f"{len(c_beta)} C-beta, {len(chirals)} chiral."]
    if rama:
        worst = sorted(rama, key=lambda item: item[2])[:3]
        detail = ", ".join(f"{_rama_spec(item)} ({item[2]:.3f})"
                           for item in worst)
        parts.append(f"Worst Ramachandran: {detail}.")
    if overlaps:
        parts.append(f"Worst clashes: {_clash_detail(overlaps, 3)}.")
    if c_beta:
        parts.append(f"C-beta deviations: {_c_beta_detail(c_beta, 3)}.")
    if chirals:
        parts.append(f"Chiral errors: {_chiral_detail(chirals, 3)}.")
    if overlaps:
        parts.append(_GO_TO_CLASH_HINT + ".")
    return " ".join(parts)


def _coot_blob_cut_off() -> float:
    try:
        return float(coot.get_text_for_find_waters_sigma_cut_off())
    except Exception:
        return 1.4


@command(template=["find [unmodelled] blobs [[of|in|for] model {model}] [(in|using|on) map {map}] "
                  "[above {sigma}[sigma]]",
                  "find [unmodelled] blobs [[of|in|for] model {model}] above {sigma}[sigma] "
                  "(in|using|on) map {map}"],
         synonyms={"find": ["validate", "check", "list"],
                   "unmodelled": ["unbuilt", "missing"],
                   "above": ["over", "at"],
                   "sigma": ["rmsd"]},
         examples=["find blobs", "find unmodelled blobs", "find blobs above 3 sigma",
                   "find blobs in map 2 above 3 sigma", "find blobs above 3 sigma in map 2"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL, "map": ArgType.MAP, "sigma": ArgType.NUMBER},
         notes="Lists peaks of density not accounted for by the model - "
               "candidate sites for waters, ligands or unbuilt residues. "
               "The search masks out density within 1.9 A of the model and "
               "finds the peaks left over. Defaults match Coot's Find Blobs "
               "dialog: the first loaded map, at Coot's find-waters cut-off "
               "(1.4 sigma unless changed). Name another map with 'in map N' "
               "(e.g. the difference map) or a threshold with 'above 3 sigma'.")
def validate_unmodelled_blobs(model: Optional[str] = None,
                              map: Optional[str] = None,
                              sigma: Optional[str] = None) -> str:
    """Summarise unmodelled density blobs (candidate build sites)."""
    imol = resolve_model(model)
    if coot is None:
        return f"Validated model {imol}"
    cut_off = as_float(sigma, "sigma cut-off") if sigma is not None else _coot_blob_cut_off()
    maps = loaded_maps()
    if map is not None:
        imol_map = resolve_map(map)
    elif maps:
        imol_map = int(maps[0])
    else:
        imol_map = resolve_map(None)

    blobs = _as_list(coot.find_blobs_py(imol, imol_map, cut_off))
    global _last_blobs, _last_blob_volumes, _blobs_searched
    _blobs_searched = True
    if not blobs:
        _last_blobs, _last_blob_volumes = [], []
        return (f"No unmodelled blobs found in model {imol} on map {imol_map} "
                f"above {cut_off:g} sigma")

    # find_blobs_py returns [[x, y, z], volume] pairs.
    blobs.sort(key=lambda b: b[1], reverse=True)
    _last_blobs = [(b[0][0], b[0][1], b[0][2]) for b in blobs]
    _last_blob_volumes = [b[1] for b in blobs]
    worst = "; ".join(
        f"blob {i} at ({b[0][0]:.1f}, {b[0][1]:.1f}, {b[0][2]:.1f}) "
        f"vol {b[1]:.1f}"
        for i, b in enumerate(blobs[:3], start=1))
    return (f"Model {imol}: {len(blobs)} unmodelled blob(s) on map {imol_map} "
            f"above {cut_off:g} sigma. Largest: {worst}")


@command(template="go to blob {n=\\d+}",
         synonyms={"go to": ["centre on", "goto"]},
         examples=["go to blob 1"],
         category="Go to",
         arg_types={"n": BLOB_NUMBER},
         notes="Centres the view on one of the blobs from the most recent "
               "'find blobs' command, numbered from 1 (largest first). Run "
               "'find blobs' first to populate the list.")
def go_to_blob(n: str) -> str:
    """Centre the view on a blob from the last 'find blobs' result."""
    index = as_int(n, "blob number")
    if not _last_blobs:
        raise CommandError("no blobs to go to - run 'find blobs' first")
    if index < 1 or index > len(_last_blobs):
        raise CommandError(
            f"blob {index} does not exist - there are {len(_last_blobs)} "
            f"(numbered 1 to {len(_last_blobs)})")
    x, y, z = _last_blobs[index - 1]
    if coot is not None:
        coot.set_rotation_centre(x, y, z)
    return f"Centred on blob {index} at ({x:.1f}, {y:.1f}, {z:.1f})"


_CHECK = ["validate", "list", "show"]


@command(template="[check] ramachandran [outliers] [[of|in|for] model {model}]",
         synonyms={"check": _CHECK},
         examples=["check ramachandran", "check ramachandran outliers"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Lists residues in improbable regions of the Ramachandran plot "
               "(probability below 0.02). " + ACTIVE_MODEL_NOTE)
def check_ramachandran(model: Optional[str] = None) -> str:
    """List Ramachandran outliers for a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked Ramachandran for model {imol}"
    rama = _rama_improbables(imol)
    if not rama:
        return f"No Ramachandran outliers in model {imol}"
    worst = sorted(rama, key=lambda item: item[2])[:5]
    detail = ", ".join(f"{_rama_spec(item)} ({item[2]:.3f})" for item in worst)
    return f"Model {imol}: {len(rama)} Ramachandran outlier(s). Worst: {detail}"


@command(template="[check] rotamer|rotamers [outliers] [[of|in|for] model {model}]",
         synonyms={"check": _CHECK},
         examples=["check rotamers", "check rotamer outliers"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Reports the least probable side-chain rotamers (low "
               "probability = unusual). " + ACTIVE_MODEL_NOTE)
def check_rotamers(model: Optional[str] = None) -> str:
    """List the least probable rotamers for a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked rotamers for model {imol}"
    try:
        rots = _as_list(coot.rotamer_graphs_py(imol))
    except Exception:
        rots = []
    # Each entry is [chain, resno, ins_code, probability, name].
    scored = [r for r in rots if isinstance(r, (list, tuple)) and len(r) >= 5]
    if not scored:
        return f"No rotamers scored for model {imol}"
    scored.sort(key=lambda r: r[3])
    worst = scored[:5]
    detail = ", ".join(f"{r[0]}/{r[1]} {r[4]} ({r[3]:g})" for r in worst)
    return (f"Model {imol}: {len(scored)} rotamer(s) scored. "
            f"Least probable: {detail}")


@command(template="[check] clashes [[of|in|for] model {model}]",
         synonyms={"check": _CHECK + ["find"], "clashes": ["atom overlaps", "overlaps"]},
         examples=["check clashes", "check clashes of model 1"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Lists atom overlaps (steric clashes) with a clash volume "
               "above 2 A^3, naming the atom pair involved in each of the "
               "worst ones so you can go straight to them. " + ACTIVE_MODEL_NOTE)
def check_clashes(model: Optional[str] = None) -> str:
    """List steric clashes (atom overlaps) for a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked clashes for model {imol}"
    overlaps = _atom_overlaps(imol)
    _remember_clashes(imol, overlaps)
    if not overlaps:
        return f"No significant clashes in model {imol}"
    return (f"Model {imol}: {len(overlaps)} clash(es). Worst: "
            f"{_clash_detail(overlaps, 5)}. {_GO_TO_CLASH_HINT}")


@command(template="go to clash {n=\\d+}",
         synonyms={"go to": ["centre on", "goto", "zoom to"]},
         examples=["go to clash 1"],
         category="Go to",
         arg_types={"n": CLASH_NUMBER},
         notes="Frames one of the clashes found by the most recent 'check "
               "clashes' OR 'validate anomalies', numbered from 1 (largest "
               "first). Unlike going to a residue, this fits BOTH clashing "
               "residues in the view - a clash is a relationship between two "
               "things and you cannot judge it while one of them is off "
               "screen. Either command populates the list, so there is no "
               "need to re-run the clash search if you have already validated.")
def go_to_clash(n: str) -> str:
    """Centre and zoom on one clash from the last clash search."""
    from coot_commands import focus
    from coot_commands.scoring import format_atom_spec
    index = as_int(n, "clash number")
    if not _last_clashes:
        raise CommandError("no clashes to go to - run 'check clashes' or "
                           "'validate anomalies' first")
    if index < 1 or index > len(_last_clashes):
        raise CommandError(
            f"clash {index} does not exist - there are {len(_last_clashes)} "
            f"(numbered 1 to {len(_last_clashes)})")
    imol, spec_1, spec_2 = _last_clashes[index - 1]
    pair = f"{format_atom_spec(spec_1)} - {format_atom_spec(spec_2)}"
    if focus.show_contact(imol, spec_1, spec_2) is None:
        return f"Could not frame clash {index} ({pair})"
    return f"Framed clash {index}: {pair}"


@command(template="[check] (cis peptide|cis peptides) [[of|in|for] model {model}]",
         synonyms={"check": _CHECK + ["find"]},
         examples=["check cis peptides", "check cis peptides of model 1"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Counts cis peptide bonds. Cis peptides before proline are "
               "common and usually fine; other cis peptides are worth "
               "checking. " + ACTIVE_MODEL_NOTE)
def check_cis_peptides(model: Optional[str] = None) -> str:
    """Count cis peptide bonds in a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked cis peptides for model {imol}"
    try:
        cis = _as_list(coot.cis_peptides_py(imol))
    except Exception:
        cis = []
    if not cis:
        return f"No cis peptides in model {imol}"
    return f"Model {imol}: {len(cis)} cis peptide(s)"


@command(template="[check] non-standard residue|residues [[of|in|for] model {model}]",
         synonyms={"check": _CHECK, "non-standard": ["unusual"]},
         examples=["check non-standard residues", "check non-standard residues of model 1"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Lists residue types that are not standard amino acids or "
               "water - ligands, modified residues and the like. "
               + ACTIVE_MODEL_NOTE)
def check_non_standard_residues(model: Optional[str] = None) -> str:
    """List non-standard residue types in a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked non-standard residues for model {imol}"
    try:
        names = [str(n) for n in _as_list(coot.non_standard_residue_names_py(imol))]
    except Exception:
        names = []
    if not names:
        return f"No non-standard residues in model {imol}"
    unique = sorted(set(names))
    return (f"Model {imol}: {len(unique)} non-standard residue type(s): "
            f"{', '.join(unique)}")


@command(template="[check] missing atom|atoms [[of|in|for] model {model}]",
         synonyms={"check": _CHECK + ["find"]},
         examples=["check missing atoms", "check missing atoms of model 1"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Lists residues that are missing modelled atoms. "
               + ACTIVE_MODEL_NOTE)
def check_missing_atoms(model: Optional[str] = None) -> str:
    """List residues with missing atoms in a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked missing atoms for model {imol}"
    try:
        info = _as_list(coot.missing_atom_info_py(imol))
    except Exception:
        info = []
    if not info:
        return f"No residues with missing atoms in model {imol}"
    specs = [f"{e[0]}/{e[1]}" for e in info
             if isinstance(e, (list, tuple)) and len(e) >= 2]
    shown = ", ".join(specs[:5])
    more = "" if len(specs) <= 5 else f" (+{len(specs) - 5} more)"
    return (f"Model {imol}: {len(info)} residue(s) with missing atoms: "
            f"{shown}{more}")


@command(template=["[check] (highly coordinated) water|waters [[of|in|for] model {model}]",
                   "check water|waters [[of|in|for] model {model}]"],
         synonyms={"check": _CHECK},
         examples=["check waters", "check highly coordinated waters"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Lists waters with an unusually high number of close contacts "
               "(coordination number 5 or more within 3.2 A), which may be "
               "misassigned ions. " + ACTIVE_MODEL_NOTE)
def check_waters(model: Optional[str] = None) -> str:
    """List highly-coordinated waters (possible ions) in a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Checked waters for model {imol}"
    try:
        waters = _as_list(coot.highly_coordinated_waters_py(imol, 5, 3.2))
    except Exception:
        waters = []
    if not waters:
        return f"No highly-coordinated waters in model {imol}"
    return (f"Model {imol}: {len(waters)} highly-coordinated water(s) "
            f"(possible ions)")


@command(template="open validation [overlay] [[of|in|for] model {model}]",
         synonyms={"open": ["show", "display"], "overlay": ["panel", "graph", "graphs"]},
         examples=["open validation", "open validation overlay"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Opens Coot's interactive validation overlay (Ramachandran, "
               "rotamers, density fit and more) for a model against the "
               "active map. " + ACTIVE_MODEL_NOTE + " " + ACTIVE_MAP_NOTE)
def open_validation(model: Optional[str] = None) -> str:
    """Open the interactive validation overlay for a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Opened validation overlay for model {imol}"
    imol_map = resolve_map(None)
    coot.dynamic_validation_internal(imol, imol_map)
    return f"Opened validation overlay for model {imol} against map {imol_map}"


@command(template="[show] difference map peaks [above {sigma}[sigma]] [[of|in|for] model {model}]",
         synonyms={"show": ["find", "generate", "check"], "above": ["over", "at"],
                   "sigma": ["rmsd"]},
         examples=["difference map peaks", "difference map peaks above 4 sigma"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL, "sigma": ArgType.NUMBER},
         notes="Marks peaks in the Fo-Fc difference map - candidate sites for "
               "missing atoms, waters or ligands, and for parts of the model "
               "in wrong density. Uses a 4 sigma cut-off by default. "
               "Needs a difference map to be loaded. " + ACTIVE_MODEL_NOTE)
def show_difference_map_peaks(model: Optional[str] = None,
                             sigma: Optional[str] = None) -> str:
    """Mark peaks in the difference map (missing/wrong density)."""
    imol = resolve_model(model)
    level = as_float(sigma, "sigma cut-off") if sigma is not None else 4.0
    imol_diff = first_difference_map()
    if imol_diff is None:
        raise CommandError(
            "no difference map loaded - open your data (e.g. 'load tutorial') "
            "to get an Fo-Fc difference map first")
    if coot is not None:
        # difference_map_peaks(diff_map, model, level, max_closeness,
        #                      positive, negative, around_model_only)
        coot.difference_map_peaks(imol_diff, imol, level, 2.0, 1, 1, 1)
    return (f"Marked difference map peaks for model {imol} on map "
            f"{imol_diff} above {level:g} sigma")


@command(template="[check] gln and asn [outliers] [[of|in|for] model {model}]",
         synonyms={"check": _CHECK + ["find"],
                   "gln and asn": ["gln asn", "gln/asn", "glutamine and asparagine"]},
         examples=["check gln and asn", "check gln and asn outliers"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Opens the Gln/Asn B-factor outlier analysis, flagging "
               "glutamine and asparagine side chains that may need a 180 "
               "degree flip. " + ACTIVE_MODEL_NOTE)
def check_gln_asn(model: Optional[str] = None) -> str:
    """Open the Gln/Asn side-chain flip (B-factor outlier) analysis."""
    imol = resolve_model(model)
    if coot is not None:
        coot.gln_asn_b_factor_outliers(imol)
    return f"Opened Gln/Asn outlier analysis for model {imol}"


