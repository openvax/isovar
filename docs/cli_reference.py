"""Build the option reference directly from Isovar's command parsers."""

import argparse
from html import escape

from isovar.cli.commands import COMMAND_GROUPS, COMMANDS, load_subcommand_parser


def command_parsers():
    """Yield commands in help order, descending into nested workflows."""
    for group, names in COMMAND_GROUPS:
        for name in names:
            parser = load_subcommand_parser(name)
            children = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)]
            if not children:
                yield group, name, parser
            for action in children:
                for subcommand, child in action.choices.items():
                    yield group, f"{name} {subcommand}", child


def option_markdown(name, parser):
    """Keep option spellings, units, choices and defaults in sync with help."""
    description = COMMANDS[name.split()[0]][1]
    lines = [f"# `isovar {name}`", "", description + ".", "",
             "[How settings interact](../cli-reference.md)", ""]
    for choice in parser._mutually_exclusive_groups:
        alternatives = " or ".join(f"`{a.option_strings[0]}`" for a in choice._group_actions)
        if choice.required:
            lines.extend([f"Choose one of {alternatives}.", ""])
    formatter = argparse.HelpFormatter(prog=parser.prog)
    for group in parser._action_groups:
        actions = [a for a in group._group_actions if a.option_strings and a.help != argparse.SUPPRESS]
        if not actions:
            continue
        title = "Options" if group.title == "options" else group.title
        lines.extend([f"## {title}", ""])
        for action in actions:
            flags = " / ".join(f"`{opt}`" for opt in action.option_strings)
            if action.nargs != 0:
                value = formatter._format_args(action, action.dest.upper())
                flags += f" `{value}`"
            if action.required:
                flags += " (required)"
            description = formatter._expand_help(action) if action.help else ""
            if (isinstance(action.default, (str, int, float)) and not isinstance(action.default, bool)
                    and action.default != argparse.SUPPRESS and "default" not in description.lower()):
                description += f" (default {action.default})"
            lines.extend([flags, f":   {escape(description, quote=False)}", ""])
    return "\n".join(lines)


def on_files(files, config):
    """Create a searchable page per invocation without checking in copies."""
    from mkdocs.structure.files import File

    nav = next(item["CLI reference"] for item in config.nav if "CLI reference" in item)
    groups = {}
    for group, name, parser in command_parsers():
        path = "cli/" + name.replace(" ", "-") + ".md"
        files.append(File.generated(config, path, content=option_markdown(name, parser)))
        groups.setdefault(group, []).append({name: path})
    nav[1:] = [{group: entries} for group, entries in groups.items()]
    return files


def on_page_markdown(markdown, page, config, files):
    """Link from the overview to every generated command page."""
    if page.file.src_uri != "cli-reference.md":
        return markdown
    nav = next(item["CLI reference"] for item in config.nav if "CLI reference" in item)
    for section in nav[1:]:
        for group, entries in section.items():
            markdown += f"\n## {group}\n\n"
            markdown += "\n".join(f"- [`isovar {name}`]({path})"
                                  for entry in entries for name, path in entry.items()) + "\n"
    return markdown
