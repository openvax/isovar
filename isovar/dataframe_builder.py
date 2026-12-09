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

"""Tabular DataFrame builder for variant-keyed Isovar result records."""

from collections import OrderedDict

from varcode import Variant
import pandas as pd

VALID_ELEMENT_TYPES = (int, str, bytes, float, bool)

# values of these types are automatically converted to their size or length
# unless some other conversion function is provided
COLLECTION_TYPES = (tuple, list, set, frozenset)


class DataFrameBuilder:
    """
    Helper class for constructing a DataFrame which always has fields
    of a variant (variant/chr/pos/ref/alt) as well as some subset of the fields
    from a namedtuple or ValueObject.
    """
    def __init__(
            self,
            element_class,
            field_names=None,
            exclude=None,
            converters=None,
            rename_dict=None,
            extra_column_fns=None,
            variant_columns=True,
            convert_collections_to_size=True):
        """
        Parameters
        ----------
        element_class : type
            Class of elements in this collection.

        field_names : list, optional
            If not given then we expect element_class to have a class member
            named '_fields' which is a list of field names.

        exclude : set
            Field names from element_class which should be omitted from the
            DataFrame we're building

        converters : dict
            Dictionary of names mapping to functions. These functions will be
            applied to each element of a column before it's added to the
            DataFrame.

        rename_dict : dict
            Dictionary mapping element_class field names to desired column names
            in the produced DataFrame.

        extra_column_fns : dict
            Dictionary mapping column names to functions which take a variant
            and element (such as an AlleleRead instance) and return a single
            value for each row.

        variant_columns : bool
            If True, then start with the variant's description, as in
            ``isovar run`` output, and its contig, position and alleles as
            given in the input (variant/chr/pos/ref/alt).

        convert_collections_to_size : bool
            If a value is a built-in collection (list, tuple, or set) then
            transform it to the size of that collection. If this option is False
            then collection values cause a runtime error.
        """
        self.element_class = element_class
        if exclude is None:
            exclude = set()
        if converters is None:
            converters = {}
        if rename_dict is None:
            rename_dict = {}
        if extra_column_fns is None:
            extra_column_fns = {}
        self.rename_dict = rename_dict
        self.converters = converters
        self.variant_columns = variant_columns
        self.convert_collections_to_size = convert_collections_to_size

        if field_names is None:
            assert hasattr(element_class, "_fields"), (
                "Expected %s to have member called `_fields`" % element_class)
            field_names = element_class._fields

        # remove specified field names without changing the order of the others
        self.original_field_names = [
            x
            for x in field_names
            if x not in exclude
        ]

        for name in converters:
            if name not in self.original_field_names:
                raise ValueError("No field named '%s', valid names: %s" % (
                    name,
                    self.original_field_names))

        self.renamed_field_names = [
            self.rename_dict.get(x, x)
            for x in self.original_field_names
        ]
        if self.variant_columns:
            columns_list = [
                # fields related to variant
                ("variant", []),
                ("chr", []),
                ("pos", []),
                ("ref", []),
                ("alt", []),
            ]
        else:
            columns_list = []

        for name in self.renamed_field_names:
            columns_list.append((name, []))

        self.extra_column_fns = extra_column_fns
        for column_name in self.extra_column_fns:
            columns_list.append((column_name, []))

        seen_columns = set()
        duplicate_columns = []
        for column_name, _ in columns_list:
            if column_name in seen_columns and column_name not in duplicate_columns:
                duplicate_columns.append(column_name)
            seen_columns.add(column_name)
        if duplicate_columns:
            raise ValueError(
                "Duplicate output column name(s) in DataFrameBuilder: %s"
                % (duplicate_columns,)
            )

        self.columns_dict = OrderedDict(columns_list)

    def add(self, variant, element):
        """
        Add one row to the DataFrame

        Parameters
        ----------
        variant : varcode.Variant

        element : must have type self.element_class
        """
        pending = []
        if self.variant_columns:
            assert isinstance(variant, Variant), \
                "Expected %s : %s to be a Variant" % (
                    variant,
                    type(variant))
            pending.extend([
                ("variant", variant.short_description),
                ("chr", variant.original_contig),
                ("pos", variant.original_start),
                ("ref", variant.original_ref),
                ("alt", variant.original_alt),
            ])
        else:
            assert variant is None

        assert isinstance(element, self.element_class), \
            "Expected %s : %s to have type %s" % (
                element, type(element), self.element_class)

        for name in self.original_field_names:
            value = getattr(element, name)

            if name in self.converters:
                fn = self.converters[name]
                value = fn(value)

            if isinstance(value, COLLECTION_TYPES) and self.convert_collections_to_size:
                value = len(value)
            elif value is None:
                value = None
            elif not isinstance(value, VALID_ELEMENT_TYPES):
                raise ValueError(
                    "Please provide a converter for field '%s' : %s to make a scalar or string" % (
                        name,
                        type(value)))

            col_name = self.rename_dict.get(name, name)
            pending.append((col_name, value))

        for column_name, fn in self.extra_column_fns.items():
            pending.append((column_name, fn(variant, element)))

        for col_name, value in pending:
            self.columns_dict[col_name].append(value)

    def add_many(self, variant, elements):
        for element in elements:
            self.add(variant, element)

    def _check_column_lengths(self):
        """
        Make sure columns are of the same length or else DataFrame construction
        will fail.
        """
        column_lengths_dict = {
            name: len(xs)
            for (name, xs)
            in self.columns_dict.items()
        }
        unique_column_lengths = set(column_lengths_dict.values())
        if len(unique_column_lengths) != 1:
            raise ValueError(
                "Mismatch between lengths of columns: %s" % (column_lengths_dict,))

    def to_dataframe(self):
        """
        Creates dataframe from accumulated rows

        Returns
        -------
        pandas.DataFrame
        """
        self._check_column_lengths()
        return pd.DataFrame(self.columns_dict)
