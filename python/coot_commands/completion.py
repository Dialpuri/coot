# coot_commands/completion.py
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

"""Tab completion for the Coot command interface.

Keywords come from each command's ``examples``, matched against the
command's own regex; argument values come from its ``arg_types``.
"""

from __future__ import annotations

from typing import List, Sequence, Tuple

from coot_commands.registry import all_commands, normalise
from coot_commands.types import ArgType

# Leading verbs that are interchangeable across the validation family.
# "show", "list" and "find" are deliberately left out: they head their own
# curated families ("show model", "list maps", "find ligand") and must not be
# broadened with validation nouns.
_INTERCHANGEABLE_LEAD_VERBS = frozenset({"check", "validate"})


def _spec_candidates(spec: object) -> List[str]:
    """Resolve an ``arg_types`` entry to its current candidate strings."""
    if spec is None:
        return []
    getter = getattr(spec, "candidates", None)
    if callable(getter):
        try:
            return [str(v) for v in getter()]
        except Exception:
            return []
    if callable(spec):
        try:
            return [str(v) for v in spec()]
        except Exception:
            return []
    if isinstance(spec, str):
        return [spec]
    try:
        return [str(v) for v in spec]
    except TypeError:
        return []


def _spec_candidates_for(spec: object, partial: str) -> List[str]:
    """Candidates for *spec* aware of the *partial* word being completed."""
    getter = getattr(spec, "candidates_for", None)
    if callable(getter):
        try:
            return [str(v) for v in getter(partial)]
        except Exception:
            return []
    return _spec_candidates(spec)


def _spec_label(spec: object, value: str) -> str:
    """Display label for an argument *value*, or the value itself."""
    labeller = getattr(spec, "label", None)
    if callable(labeller):
        try:
            return str(labeller(value))
        except Exception:
            return value
    return value


def _example_words(cmd, example: str) -> Tuple[List[str], List[bool], List]:
    """Split *example* into words, marking which are argument values.

    Returns ``(words, is_arg, arg_name)`` parallel lists.
    """
    ex = normalise(example)
    words = ex.split(" ") if ex else []
    is_arg = [False] * len(words)
    arg_name: List = [None] * len(words)

    match = cmd.regex.match(ex)
    if match:
        # A word is a value when it overlaps a group's span, so a value that
        # spans several words ("A 45") or shares one ("A/45-50") marks them.
        starts = []
        pos = 0
        for word in words:
            starts.append(pos)
            pos += len(word) + 1
        for name in cmd.regex.groupindex:
            begin, end = match.span(name)
            if begin < 0:
                continue
            for i, word in enumerate(words):
                if arg_name[i] is None and begin < starts[i] + len(word) and starts[i] < end:
                    is_arg[i] = True
                    arg_name[i] = name
    return words, is_arg, arg_name


def _prefix_matches(cmd, words_ex, is_arg, arg_name, fixed) -> bool:
    """Do the already-typed *fixed* words fit this example's earlier words?

    An argument word matches a typed value only when that value is one of the
    argument's current candidates - otherwise "perspective view" would let
    "view" be offered after any first word.  When an argument has no
    candidates to check against we accept the typed value.
    """
    for i, typed in enumerate(fixed):
        if is_arg[i]:
            spec = cmd.arg_types.get(arg_name[i])
            options = _spec_candidates(spec)
            if (options or spec is ArgType.SELECTION) and typed.lower() not in {o.lower() for o in options}:
                return False
        elif words_ex[i].lower() != typed.lower():
            if not _is_verb_synonym(cmd, words_ex, i, typed):
                return False
    return True


def _is_verb_synonym(cmd, words_ex, i, typed) -> bool:
    """Is *typed* an accepted stand-in for this example's leading verb?"""
    if i != 0:
        return False
    if typed.lower() not in _INTERCHANGEABLE_LEAD_VERBS:
        return False
    if words_ex[i].lower() not in _INTERCHANGEABLE_LEAD_VERBS:
        return False
    swapped = [typed, *words_ex[1:]]
    return bool(cmd.regex.match(normalise(" ".join(swapped))))


def _sorted(candidates: Sequence[str]) -> List[str]:
    """Sort candidates numerically when they are all numbers, else by name."""
    items = list(candidates)
    if items and all(c.isdigit() for c in items):
        return sorted(items, key=int)
    return sorted(items)


def _common_prefix(strings: Sequence[str]) -> str:
    """Longest common (case-sensitive) prefix of *strings*."""
    if not strings:
        return ""
    lo = min(strings)
    hi = max(strings)
    n = 0
    for a, b in zip(lo, hi):
        if a != b:
            break
        n += 1
    return lo[:n]


def _gather(fixed: Sequence[str], partial: str) -> dict:
    """Candidate next words after the *fixed* words, filtered by *partial*.

    Returns a dict mapping each candidate value (what would be inserted) to
    a ``(label, is_arg)`` pair.
    """
    pos = len(fixed)
    partial_low = partial.lower()
    found: dict = {}
    for cmd in all_commands():
        for example in cmd.examples:
            words_ex, is_arg, arg_name = _example_words(cmd, example)
            if len(words_ex) <= pos:
                continue
            if not _prefix_matches(cmd, words_ex, is_arg, arg_name, fixed):
                continue
            if is_arg[pos]:
                spec = cmd.arg_types.get(arg_name[pos])
                for value in _spec_candidates_for(spec, partial):
                    if value.lower().startswith(partial_low):
                        found[value] = (_spec_label(spec, value), True)
            else:
                keyword = words_ex[pos]
                if keyword.lower().startswith(partial_low):
                    found.setdefault(keyword, (keyword, False))
    return found


def _is_complete(words: Sequence[str]) -> bool:
    """Do the joined *words* already form a complete, dispatchable command?"""
    text = normalise(" ".join(words))
    if not text:
        return False
    return any(m and m.end() == len(text)
               for m in (cmd.regex.match(text) for cmd in all_commands()))


def _extend_forced(fixed: List[str]) -> List[str]:
    """Pull in any further words that are forced, for multi-word completion.

    Stops at a complete command, an ambiguous choice, or an argument value.
    """
    while not _is_complete(fixed):
        nxt = _gather(fixed, "")
        if len(nxt) != 1:
            break
        value, (_, is_arg) = next(iter(nxt.items()))
        if is_arg:
            break
        fixed = fixed + [value]
    return fixed


def complete(text: str) -> Tuple[str, List[str]]:
    """Complete the command line *text*.

    Returns ``(replacement, options)``:

    * *replacement* is the new command-line text.  It is empty when there is
      nothing to complete or no progress can be made.
    * *options* is non-empty only when the completion is ambiguous.
    """
    raw = text or ""
    norm = normalise(raw)
    trailing_space = bool(raw) and raw[-1].isspace()
    words = norm.split(" ") if norm else []

    if trailing_space or not words:
        fixed, partial = words, ""
    else:
        fixed, partial = words[:-1], words[-1]

    found = _gather(fixed, partial)
    if not found:
        return "", []

    ordered = _sorted(list(found))
    if len(ordered) == 1:
        value = ordered[0]
        chosen = fixed + [value]
        if not found[value][1]:  # a keyword, so a tail may follow
            chosen = _extend_forced(chosen)
        # A directory path ends in "/": no trailing space, so a further Tab
        # descends into it.
        if value.endswith("/"):
            return " ".join(chosen), []
        return " ".join(chosen) + " ", []

    # The prefix is computed from the values (what gets inserted), while the
    # options shown to the user carry their display labels.
    prefix = _common_prefix(ordered)
    word = prefix if len(prefix) >= len(partial) else partial
    replacement = " ".join(fixed + [word]) if (fixed or word) else ""
    return replacement, [found[v][0] for v in ordered]
