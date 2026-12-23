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

"""
Export the reference sequence and reading frame around each variant, grouped
across the coding transcripts which share them.
"""

from .commands import run_dataframe_command
from .output_args import add_output_args
from .reference_context_args import (
    make_reference_context_arg_parser,
    reference_contexts_dataframe_from_args,
)

def make_parser(prog=None):
    return add_output_args(
        make_reference_context_arg_parser(prog=prog, description=__doc__),
        filename="isovar-reference-contexts.csv",
        description="Output table of reference contexts",
    )


parser = make_parser()


def run(args=None, *, prog=None):
    run_dataframe_command(make_parser(prog), reference_contexts_dataframe_from_args, args)
