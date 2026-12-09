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

from collections import namedtuple, OrderedDict
import pytest
from varcode import Variant
import pandas as pd

from isovar.dataframe_builder import DataFrameBuilder

TestClass = namedtuple("TestClass", "a b c")
test_obj = TestClass(a=1, b="s", c=3.0)
test_variant = Variant("X", 10, "CC", "C")


def check_same_dataframes(df, expected):
    assert len(df.columns) == len(expected.columns)
    assert all(x == y for (x, y) in zip(df.columns, expected.columns)), \
        (df.columns, expected.columns)
    # need to aggregate twice because the first time just rolls up each column,
    # giving us a boolean Series
    assert (df == expected).all().all(), "Expected %s == %s" % (df, expected)


def test_dataframe_builder():
    df_builder = DataFrameBuilder(TestClass)
    df_builder.add(test_variant, test_obj)
    df = df_builder.to_dataframe()
    expected = pd.DataFrame(OrderedDict([
        ("variant", [test_variant.short_description]),
        ("chr", ["X"]),
        ("pos", [10]),
        ("ref", ["CC"]),
        ("alt", ["C"]),
        ("a", [test_obj.a]),
        ("b", [test_obj.b]),
        ("c", [test_obj.c]),
    ]))
    check_same_dataframes(df, expected)


def test_dataframe_builder_rename():
    df_builder = DataFrameBuilder(
        TestClass,
        rename_dict={"a": "A", "b": "B", "c": "C"})
    df_builder.add(test_variant, test_obj)
    df = df_builder.to_dataframe()
    expected = pd.DataFrame(OrderedDict([
        ("variant", [test_variant.short_description]),
        ("chr", ["X"]),
        ("pos", [10]),
        ("ref", ["CC"]),
        ("alt", ["C"]),
        ("A", [test_obj.a]),
        ("B", [test_obj.b]),
        ("C", [test_obj.c]),
    ]))
    check_same_dataframes(df, expected)


def test_dataframe_rename_and_converters():
    df_builder = DataFrameBuilder(
        TestClass,
        rename_dict={"a": "A", "b": "B", "c": "C"},
        converters=dict(a=float, c=int))
    df_builder.add(test_variant, test_obj)
    df = df_builder.to_dataframe()
    expected = pd.DataFrame(OrderedDict([
        ("variant", [test_variant.short_description]),
        ("chr", ["X"]),
        ("pos", [10]),
        ("ref", ["CC"]),
        ("alt", ["C"]),
        ("A", [float(test_obj.a)]),
        ("B", [test_obj.b]),
        ("C", [int(test_obj.c)]),
    ]))
    check_same_dataframes(df, expected)


def test_dataframe_rename_and_converters_and_exclude():
    df_builder = DataFrameBuilder(
        TestClass,
        rename_dict={"c": "C"},
        converters=dict(c=int),
        exclude=["a", "b"])
    df_builder.add(test_variant, test_obj)
    df = df_builder.to_dataframe()
    expected = pd.DataFrame(OrderedDict([
        ("variant", [test_variant.short_description]),
        ("chr", ["X"]),
        ("pos", [10]),
        ("ref", ["CC"]),
        ("alt", ["C"]),
        ("C", [int(test_obj.c)]),
    ]))
    check_same_dataframes(df, expected)


def test_dataframe_builder_rejected_row_does_not_corrupt_columns():
    """Regression test for #789: a failed add() must leave prior valid rows exportable."""
    Row = namedtuple("Row", "name count")
    b = DataFrameBuilder(Row, variant_columns=False)
    b.add(None, Row("a", 1))
    with pytest.raises(ValueError, match="converter"):
        b.add(None, Row("b", {}))
    b.add(None, Row("c", 3))
    df = b.to_dataframe()
    assert df["name"].tolist() == ["a", "c"]
    assert df["count"].tolist() == [1, 3]


def test_dataframe_builder_rejected_extra_column_fn_or_bad_element_is_atomic():
    """Regression test for #789: failure in extra_column_fns or element check rolls back."""
    Row = namedtuple("Row", "name count")

    def boom(variant, element):
        if element.count < 0:
            raise RuntimeError("negative count")
        return element.count * 2

    b = DataFrameBuilder(Row, variant_columns=True, extra_column_fns={"doubled": boom})
    b.add(test_variant, Row("a", 1))
    with pytest.raises(RuntimeError, match="negative count"):
        b.add(test_variant, Row("b", -1))
    with pytest.raises(AssertionError):
        b.add(test_variant, ("wrong", "type"))
    b.add(test_variant, Row("c", 3))
    df = b.to_dataframe()
    assert df["name"].tolist() == ["a", "c"]
    assert df["doubled"].tolist() == [2, 6]
    assert len(df["variant"]) == 2


def test_dataframe_builder_rejects_colliding_output_column_names():
    """Regression test for #790: colliding output column names raise ValueError at construction."""
    Row = namedtuple("Row", "a b")

    # Two fields renamed to the same output column
    with pytest.raises(ValueError, match="Duplicate output column"):
        DataFrameBuilder(Row, variant_columns=False, rename_dict={"a": "value", "b": "value"})

    # Field renamed to collide with another unrenamed field
    with pytest.raises(ValueError, match="Duplicate output column"):
        DataFrameBuilder(Row, variant_columns=False, rename_dict={"a": "b"})

    # Field colliding with variant columns
    VarRow = namedtuple("VarRow", "chr val")
    with pytest.raises(ValueError, match="Duplicate output column"):
        DataFrameBuilder(VarRow, variant_columns=True)

    # extra_column_fns colliding with field or variant column
    with pytest.raises(ValueError, match="Duplicate output column"):
        DataFrameBuilder(Row, variant_columns=False, extra_column_fns={"a": lambda v, e: 0})
    with pytest.raises(ValueError, match="Duplicate output column"):
        DataFrameBuilder(Row, variant_columns=True, extra_column_fns={"alt": lambda v, e: "A"})
