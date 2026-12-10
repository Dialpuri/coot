# coot_commands/registry.py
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

"""Command registry and matching engine for the Coot command interface."""

from __future__ import annotations

import re
from typing import Callable, Dict, Iterable, Optional

from coot_commands.types import NoMatch

Handler = Callable[..., str]

# Maps a regex named group to the kind of value it accepts.  Used only by the
# completion engine.
ArgTypes = Dict[str, object]


class Command:
    """A single registered command: a pattern, a handler, and metadata."""

    def __init__(self, pattern: str, handler: Handler, help_text: str,
                 examples: Iterable[str], category: str,
                 notes: Optional[str],
                 arg_types: Optional[ArgTypes] = None) -> None:
        self.regex = re.compile(pattern, re.IGNORECASE)
        self.pattern = pattern
        self.handler = handler
        self.help_text = help_text
        self.examples = tuple(examples)
        self.category = category
        self.notes = notes
        self.arg_types = dict(arg_types) if arg_types else {}

    @property
    def name(self) -> str:
        return self.handler.__name__

    @property
    def description(self) -> str:
        """The long-form description: the handler docstring, if any."""
        return (self.handler.__doc__ or "").strip()


# The first pattern that matches wins, so more specific patterns should be
# registered first (within a module, that means declaring them earlier).
_COMMANDS = []


def command(pattern: str, help: Optional[str] = None,
            examples: Iterable[str] = (), category: str = "General",
            notes: Optional[str] = None,
            arg_types: Optional[ArgTypes] = None) -> Callable[[Handler], Handler]:
    """Decorator registering *handler* for inputs matching *pattern*.

    Named groups become keyword arguments passed to the handler; an omitted
    optional group arrives as ``None``.

    * *help* - one-line summary (defaults to the handler docstring's first
      line).
    * *examples* - example input strings; the first is treated as the
      canonical form. Use British spelling as the primary example.
    """
    def decorator(handler: Handler) -> Handler:
        doc_first_line = (handler.__doc__ or "").strip().splitlines()
        default_help = doc_first_line[0] if doc_first_line else ""
        help_text = help if help is not None else default_help
        _COMMANDS.append(Command(pattern, handler, help_text, examples,
                                 category, notes, arg_types))
        return handler
    return decorator


def all_commands() -> list[Command]:
    """Return the list of registered :class:`Command` objects."""
    return list(_COMMANDS)


def normalise(text: str) -> str:
    """Collapse runs of whitespace and strip the ends."""
    return re.sub(r"\s+", " ", text.strip())


def unmatched_examples() -> list[tuple[str, str]]:
    """Return ``(command_name, example)`` pairs that don't match their command.

    Tab completion learns a command's shape by matching examples against the
    regex, so a non-matching example mis-classifies its words.
    """
    problems = []
    for cmd in _COMMANDS:
        for example in cmd.examples:
            if not cmd.regex.match(normalise(example)):
                problems.append((cmd.name, example))
    return problems


def dispatch(text: str) -> Optional[str]:
    """Find and run the command matching *text*.

    Returns the handler's result string, or ``None`` if nothing matched.
    Handler exceptions propagate to the caller.
    """

    # 20260720-PE not ready yet
    from coot_commands.speech import from_speech
    norm = normalise(from_speech(text))
    for cmd in _COMMANDS:
        match = cmd.regex.match(norm)
        if match:
            try:
                return cmd.handler(**match.groupdict())
            except NoMatch:
                continue
    return None
