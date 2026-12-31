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

import inspect
from pathlib import Path
import re
import runpy
import shlex

from isovar import IsovarResult, run_isovar
from isovar.default_parameters import DEFAULT_FILTER_FLAGS

ROOT = Path(__file__).resolve().parent.parent


def test_run_isovar_docstring_documents_every_parameter():
    doc = run_isovar.__doc__ or ""
    for name in inspect.signature(run_isovar).parameters:
        assert re.search(r"^\s*%s : " % name, doc, re.M), "%s undocumented" % name


def test_results_guide_filter_names_are_isovar_result_properties():
    guide = (ROOT / "docs" / "results.md").read_text()
    thresholds = re.findall(r"""['"](?:min|max)_([a-z_]+)['"]""", guide)
    negated_flags = re.findall(r"`not_([a-z_]+)`", guide)
    assert thresholds and negated_flags
    for name in thresholds + negated_flags + list(DEFAULT_FILTER_FLAGS):
        assert hasattr(IsovarResult, name), name
    for name in DEFAULT_FILTER_FLAGS:
        assert "`%s`" % name in guide, name


REPOSITORY_URL = "https://github.com/openvax/isovar/blob/master/"


PAGES = [ROOT / "README.md", ROOT / "CHANGELOG.md", ROOT / "RELEASING.md",
         *(ROOT / "docs").rglob("*.md")]


def heading_anchors(text):
    """GitHub's anchors for a Markdown page's headings, outside code blocks."""
    anchors, fenced = set(), False
    for line in text.splitlines():
        if line.startswith("```"):
            fenced = not fenced
        elif not fenced and re.match(r"#{1,6} ", line):
            slug = re.sub(r"[^\w\- ]", "", line.lstrip("#").strip().lower()).replace(" ", "-")
            anchor, n = slug, 0
            while anchor in anchors:
                n += 1
                anchor = "%s-%d" % (slug, n)
            anchors.add(anchor)
    return anchors


def test_markdown_links_to_this_repository_resolve():
    for page in PAGES:
        for target, fragment in re.findall(r"\]\(([^)#\s]*)(?:#([^)\s]*))?\)", page.read_text()):
            if target.startswith(REPOSITORY_URL):
                path = ROOT / target[len(REPOSITORY_URL):]
            elif "://" in target or target.startswith("mailto:"):
                continue
            else:
                path = page.parent / target if target else page
            assert path.exists(), "%s links to missing %s" % (page.name, target)
            if fragment and path.suffix == ".md":
                assert fragment in heading_anchors(path.read_text()), (
                    "%s links to missing section %s#%s" % (page.name, target, fragment))


def test_quick_start_matches_b16_and_support_filter_example(tmp_path):
    from isovar.cli.commands import run
    import csv

    folder = ROOT / "tests/data/b16.f10"
    vcf = str(folder / "b16.vcf")
    bam = str(folder / "b16.combined.sorted.bam")
    results = run_isovar(variants=vcf, alignment_file=bam)
    lines = []
    for result in results:
        protein = result.top_protein_sequence
        lines.append(f"{result.variant.contig} {result.num_alt_fragments} "
                     f"{protein.amino_acids if protein is not None else '-'}")
    for page in [ROOT / "README.md", ROOT / "docs/README.md"]:
        example = page.read_text().split("## Quick start\n", 1)[1]
        displayed = example.split("```text\n", 1)[1].split("```", 1)[0].splitlines()
        assert sorted(displayed) == sorted(lines)
    assert {r.variant.contig for r in results if r.passes_all_filters} == {"13", "9", "X"}
    out = tmp_path / "min20.tsv"
    run(["run", "--vcf", vcf, "--bam", bam, "--min-alt-rna-fragments", "20",
         "--output-columns", "variant", "num_alt_fragments", "passes_all_filters", "-o", str(out)])
    with out.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 4
    assert sorted(int(r["num_alt_fragments"]) for r in rows if r["passes_all_filters"] == "True") == [21, 53]


def test_option_reference_covers_all_command_parsers_and_documented_examples(tmp_path, monkeypatch):
    from isovar.cli.commands import COMMANDS, load_subcommand_parser

    hook = runpy.run_path(str(ROOT / "docs/cli_reference.py"))
    names = set()
    for _, name, parser in hook["command_parsers"]():
        names.add(name)
        markdown = hook["option_markdown"](name, parser)
        for action in parser._actions:
            for flag in action.option_strings:
                assert f"`{flag}`" in markdown, (name, flag)
        if name == "evidence-report":
            assert "--sv-max-read-groups" not in markdown
    assert {name.split()[0] for name in names} == set(COMMANDS)
    assert {"isoforms reconstruct", "isoforms quantify", "isoforms quantify-long-reads"} <= names

    # A profile is read at parse time, before the alignment is opened.
    monkeypatch.chdir(tmp_path)
    guide = (ROOT / "docs/read-end-inference.md").read_text()
    (tmp_path / "library.json").write_text(guide.split("```json\n", 1)[1].split("```", 1)[0])
    for page in [ROOT / "README.md", *(ROOT / "docs").rglob("*.md")]:
        for block in re.findall(r"^```(?:sh|bash|shell|console)\s*\n([\s\S]*?)^```", page.read_text(), re.M):
            for line in block.replace("\\\n", " ").splitlines():
                if not line.strip().startswith("isovar "):
                    continue
                _, name, *args = shlex.split(line, comments=True)
                if name.startswith("-"):
                    args.insert(0, name)
                    name = "run"
                assert name in COMMANDS, (page, line)
                load_subcommand_parser(name).parse_args(args)
