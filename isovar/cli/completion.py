# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Shell tab completion (argcomplete) helpers for the isovar command line."""

import os

import argcomplete


def is_completing(environ=None):
    """Return whether this process is answering a shell completion request.

    Parameters
    ----------
    environ : mapping, optional
        Environment to inspect. Defaults to ``os.environ``.

    Returns
    -------
    bool
        True when argcomplete's ``_ARGCOMPLETE`` variable is set.
    """
    environ = os.environ if environ is None else environ
    return "_ARGCOMPLETE" in environ


def _completion_words_and_prefix(environ=None):
    """Return ``(words_from_prog, cword_prefix)`` for the active completion request."""
    environ = os.environ if environ is None else environ
    if not is_completing(environ):
        return None, ""
    comp_line = environ.get("COMP_LINE", "")
    comp_point = int(environ.get("COMP_POINT", len(comp_line)))
    _, prefix, _, words, _ = argcomplete.split_line(comp_line, comp_point)
    words = words[int(environ["_ARGCOMPLETE"]) - 1:]
    return words, prefix


def completing_subcommand(subcommands, environ=None):
    """Return the subcommand already typed on the line being completed.

    Parameters
    ----------
    subcommands : collection of str
        Subcommand names the program accepts.
    environ : mapping, optional
        Environment holding argcomplete's ``COMP_LINE``, ``COMP_POINT`` and
        ``_ARGCOMPLETE`` variables. Defaults to ``os.environ``.

    Returns
    -------
    str or None
        The word after the program name when it is one of ``subcommands``
        and the cursor has moved past it. None otherwise, including when
        this process is not completing.
    """
    words, _ = _completion_words_and_prefix(environ)
    if words is not None and len(words) > 1 and words[1] in subcommands:
        return words[1]
    return None


def completing_option_first(environ=None):
    """Return whether the line being completed uses option-first CLI invocation.

    Matches :func:`isovar.cli.commands.run` dispatch: option-first mode applies
    when the first token after the program name is a flag other than
    ``-h``/``--help``/``--version``, or when the cursor is currently completing
    a leading flag token (such as ``isovar --v`` or ``isovar --vc``; #1143).

    Parameters
    ----------
    environ : mapping, optional
        Environment holding argcomplete's ``COMP_LINE``, ``COMP_POINT`` and
        ``_ARGCOMPLETE`` variables. Defaults to ``os.environ``.

    Returns
    -------
    bool
        True when completion should attach the option-first pipeline parser.
    """
    words, prefix = _completion_words_and_prefix(environ)
    if words is None:
        return False
    if len(words) > 1:
        first = words[1]
        return first.startswith("-") and first not in {"-h", "--help", "--version"}
    return len(words) == 1 and prefix.startswith("-")
