# Embed the Isovar CLI in another tool

## Inheriting reconstruction settings

`isovar.PROTEIN_SEQUENCE_DEFAULTS` is a read-only mapping of constructor
keywords. A length of `None` asks Isovar to derive the target. Inspect
`isovar.ProteinSequenceCreator().settings()` for the effective values.

```python
from argparse import ArgumentParser

from isovar import ProteinSequenceCreator
from isovar.cli import (
    RECONSTRUCTION_ARG_GROUP_TITLE,
    add_reconstruction_args,
    reconstruction_kwargs_from_args,
)

parser = ArgumentParser()
# Single-group layout for embedded CLIs (for example Topiary); omit group_title
# to keep the default three-group layout.
add_reconstruction_args(parser, group_title=RECONSTRUCTION_ARG_GROUP_TITLE)
args = parser.parse_args(["--min-variant-sequence-coverage", "0"])
creator = ProteinSequenceCreator(**reconstruction_kwargs_from_args(args))
```

You can also pass an existing `argparse._ArgumentGroup` via `group=...` to place
the reconstruction flags inside a caller-managed section. Omitted flags
remain `None` on the parsed namespace so DNA-only callers can detect explicit
RNA flags cleanly before calling `reconstruction_kwargs_from_args(args)`.

For a complete RNA CLI, use `isovar.cli.make_isovar_arg_parser()`.
Pass `consolidated_layout=True` for the pipeline-ordered grouping used by
`isovar run` (variants, matched germline, and DNA/ORF annotation, followed by
RNA inputs, read handling, assembly and translation, structural variants,
phasing, support filters, execution, and outputs). Leave `consolidated_layout=False`
(the default) to keep the legacy section titles expected by downstream help
topics such as `vaxrank help isovar`.
Pass `defer_defaults=("min_variant_sequence_coverage",)`, for example, to
distinguish omission from an explicit value while merging configuration.
Resolve omitted settings from the mapping after applying user overrides.
Use `isovar.cli.sv_kwargs_from_args` to forward search limits and
`isovar.cli.nc_orf_catalog_from_args` to resolve the RNA catalog.
