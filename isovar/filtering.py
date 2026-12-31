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
Functions used to annotate IsovarResult objects with filters.
"""

from collections import OrderedDict
import operator


_UNRESOLVED_FILTER = object()

# IsovarResult properties whose evaluation depends on ``predicted_effect``.
# When an IsovarResult carries a deferred ``predicted_effect`` loader (e.g. a
# zero-alt-read variant in ``run_isovar``), filters referencing these fields
# are deferred until actually needed so ``passes_all_filters`` can short-circuit
# on cheap read/protein filters without invoking Varcode effect prediction.
_PREDICTED_EFFECT_FILTER_FIELDS = frozenset({
    "has_protein_changing_predicted_effect",
    "predicted_effect_modifies_protein_sequence",
    "has_reference_protein_sequence_from_predicted_effect",
    "has_mutant_protein_sequence_from_predicted_effect",
    "protein_sequence_matches_predicted_mutation_effect",
    "num_amino_acid_mismatches_from_predicted_effect",
    "num_amino_acid_mismatches_from_reference",
    "protein_sequence_matches_reference",
    "protein_sequence_different_from_reference",
})


def _evaluate_single_boolean_filter(isovar_result, boolean_filter_name, boolean_field_name, negate):
    field_value = getattr(isovar_result, boolean_field_name)
    if field_value is None:
        field_value = False
    elif field_value not in {True, False}:
        raise ValueError("Expected filter '%s' to be boolean but got %s" % (
            boolean_filter_name,
            field_value))
    return not field_value if negate else field_value


def _evaluate_single_threshold_filter(isovar_result, field_name, min_or_max, threshold):
    comparison_fn = operator.ge if min_or_max == "min" else operator.le
    field_value = getattr(isovar_result, field_name)
    return field_value is not None and comparison_fn(field_value, threshold)


def _has_property_without_eval(isovar_result, field_name):
    return hasattr(type(isovar_result), field_name) or field_name in isovar_result.__dict__


def _reconstruct_deferred_filter_values(entries, pending, result):
    rebuilt = _DeferredFilterValues(result)
    for key, value in entries:
        OrderedDict.__setitem__(rebuilt, key, _UNRESOLVED_FILTER if key in pending else value)
    rebuilt._pending.update(pending)
    return rebuilt


class _DeferredFilterValues(OrderedDict):
    """OrderedDict of filter outcomes that evaluates predicted-effect filters lazily.

    Preserves exact key order and ``OrderedDict`` semantics while allowing
    ``IsovarResult.passes_all_filters`` to short-circuit on already-evaluated
    read/protein filters without triggering deferred Varcode effect prediction.
    """

    def __init__(self, result, initial_items=()):
        super().__init__()
        self._result = result
        self._pending = {}
        for key, value in initial_items:
            OrderedDict.__setitem__(self, key, value)

    def _set_deferred(self, key, spec):
        OrderedDict.__setitem__(self, key, _UNRESOLVED_FILTER)
        self._pending[key] = spec

    def _resolve_key(self, key):
        spec = self._pending.pop(key)
        kind = spec[0]
        if kind == "bool":
            _, field_name, negate = spec
            value = _evaluate_single_boolean_filter(self._result, key, field_name, negate)
        else:
            _, field_name, min_or_max, threshold = spec
            value = _evaluate_single_threshold_filter(self._result, field_name, min_or_max, threshold)
        OrderedDict.__setitem__(self, key, value)
        return value

    def _materialize_all(self):
        if self._pending:
            for key in list(self._pending):
                self._resolve_key(key)

    def _rebind(self, new_result):
        if not self._pending:
            return OrderedDict(self)
        rebound = _DeferredFilterValues(new_result)
        for key, value in OrderedDict.items(self):
            OrderedDict.__setitem__(rebound, key, value)
        rebound._pending.update(self._pending)
        return rebound

    def all_pass(self):
        """Return whether every filter passed, checking eager filters first."""
        for key, value in OrderedDict.items(self):
            if key not in self._pending and not value:
                return False
        for key in list(self._pending):
            if not self._resolve_key(key):
                return False
        return True

    def __getitem__(self, key):
        if key in self._pending:
            return self._resolve_key(key)
        return super().__getitem__(key)

    def get(self, key, default=None):
        if key in self:
            return self[key]
        return default

    def __setitem__(self, key, value):
        self._pending.pop(key, None)
        super().__setitem__(key, value)

    def __delitem__(self, key):
        self._pending.pop(key, None)
        super().__delitem__(key)

    def clear(self):
        self._pending.clear()
        super().clear()

    def pop(self, key, default=_UNRESOLVED_FILTER):
        if key in self._pending:
            self._resolve_key(key)
        if default is _UNRESOLVED_FILTER:
            return super().pop(key)
        return super().pop(key, default)

    def popitem(self, last=True):
        self._materialize_all()
        return super().popitem(last=last)

    def setdefault(self, key, default=None):
        if key in self:
            return self[key]
        self[key] = default
        return default

    def update(self, *args, **kwargs):
        other = OrderedDict(*args, **kwargs)
        for key, value in other.items():
            self[key] = value

    def values(self):
        self._materialize_all()
        return super().values()

    def items(self):
        self._materialize_all()
        return super().items()

    def copy(self):
        self._materialize_all()
        return OrderedDict(self)

    def __eq__(self, other):
        self._materialize_all()
        if isinstance(other, _DeferredFilterValues):
            other._materialize_all()
        return super().__eq__(other)

    def __ne__(self, other):
        self._materialize_all()
        if isinstance(other, _DeferredFilterValues):
            other._materialize_all()
        return super().__ne__(other)

    def __repr__(self):
        self._materialize_all()
        return super().__repr__()

    def __reduce__(self):
        if not self._pending:
            return (OrderedDict, (list(OrderedDict.items(self)),))
        entries = [
            (key, None if key in self._pending else value)
            for key, value in OrderedDict.items(self)
        ]
        return (_reconstruct_deferred_filter_values, (entries, dict(self._pending), self._result))

    def __reduce_ex__(self, protocol):
        return self.__reduce__()


def evaluate_threshold_filters(isovar_result, filter_thresholds):
    """
    Helper method used by apply_filters

    Parameters
    ----------
    isovar_result : IsovarResult

    filter_thresholds : dict or OrderedDict
        Names like "min_num_alt_reads" or "max_fraction_other_fragments"
        mapped to cutoffs. The text after "min_" or "max_" names a numeric
        property of IsovarResult; "min" filters require value >= cutoff and
        "max" filters require value <= cutoff. A property that is None, such
        as a top-protein measure when there is no protein, fails the filter.

    Returns OrderedDict
    """
    filter_values_dict = OrderedDict()
    for name, threshold in filter_thresholds.items():
        parts = name.split("_")
        min_or_max = parts[0]
        field_name = "_".join(parts[1:])
        if min_or_max == "min":
            comparison_fn = operator.ge
        elif min_or_max == "max":
            comparison_fn = operator.le
        else:
            raise ValueError(
                "Invalid filter '%s', must start with 'min' or 'max'" % name)
        if hasattr(isovar_result, field_name):
            field_value = getattr(isovar_result, field_name)
        else:
            raise ValueError(
                "Invalid filter '%s' IsovarResult does not have property '%s'" % (
                    name,
                    field_name))
        filter_values_dict[name] = field_value is not None and comparison_fn(field_value, threshold)
    return filter_values_dict


def evaluate_boolean_filters(isovar_result, filter_flags):
    """
    Helper function used by apply_filters.

    Parameters
    ----------
    isovar_result : IsovarResult

    filter_flags : list of str
        Every element should be a boolean property of IsovarResult
        or "not_" and the name of a property to be negated.

    Returns OrderedDict
    """
    filter_values = OrderedDict()
    for boolean_filter_name in filter_flags:
        if boolean_filter_name.startswith("not_"):
            boolean_field_name = boolean_filter_name[4:]
            negate = True
        else:
            boolean_field_name = boolean_filter_name
            negate = False
        if hasattr(isovar_result, boolean_field_name):
            field_value = getattr(isovar_result, boolean_field_name)
        else:
            raise ValueError(
                "IsovarResult does not have field name '%s'" % boolean_field_name)
        if field_value is None:
            field_value = False
        elif field_value not in {True, False}:
            raise ValueError("Expected filter '%s' to be boolean but got %s" % (
                boolean_filter_name,
                field_value))
        filter_values[boolean_filter_name] = (
            not field_value if negate else field_value
        )
    return filter_values


def effective_filter_flags(isovar_result, filter_flags):
    """Return filter flags including native ``sv_rna_within_budget`` when SV budget applies."""
    flags = list(filter_flags) if filter_flags is not None else []
    if "sv_rna_within_budget" in flags or "not_sv_rna_within_budget" in flags:
        return flags
    if getattr(isovar_result, "sv_rna_result", None) is None:
        return flags
    is_sv = bool(getattr(getattr(isovar_result, "variant", None), "is_structural", False))
    already_tracked = "sv_rna_within_budget" in (getattr(isovar_result, "filter_values", None) or ())
    if (
        is_sv
        or not isovar_result.sv_rna_within_budget
        or already_tracked
        or bool(getattr(isovar_result, "sorted_protein_sequences", None))
    ):
        flags.append("sv_rna_within_budget")
    return flags


def evaluate_filters(
        isovar_result,
        filter_thresholds,
        filter_flags=None):
    """
    Creates a dictionary whose keys are the names of filter conditions and
    whose values are True when the result passes that filter.

    Parameters
    ----------
    isovar_result : IsovarResult

    filter_thresholds : dict or OrderedDict
        See ``evaluate_threshold_filters``.

    filter_flags : list of str
        See ``evaluate_boolean_filters``.

    Returns
    -------
    Dictionary of filter names mapped to boolean value indicating
    whether this locus passed the filter.
    """
    effective_flags = effective_filter_flags(isovar_result, filter_flags)
    filter_values_dict = evaluate_boolean_filters(isovar_result, effective_flags)
    filter_values_dict.update(
        evaluate_threshold_filters(isovar_result, filter_thresholds))
    return filter_values_dict


def apply_filters(
        isovar_result,
        filter_thresholds=None,
        filter_flags=None):
    """
    Given an IsovarResult object, evaluates given filters and returns a copy
    of the IsovarResult with the new filter values added.

    Parameters
    ----------
    isovar_result : IsovarResult

    filter_thresholds : dict or OrderedDict
        See ``evaluate_threshold_filters``.

    filter_flags : list of str
        See ``evaluate_boolean_filters``. None counts as False.

    Returns IsovarResult
    """
    if filter_thresholds is None:
        filter_thresholds = {}
    effective_flags = effective_filter_flags(isovar_result, filter_flags)
    if getattr(isovar_result, "_has_deferred_predicted_effect", False):
        existing = isovar_result.filter_values
        if isinstance(existing, _DeferredFilterValues):
            filter_values = existing._rebind(isovar_result)
            if not isinstance(filter_values, _DeferredFilterValues):
                filter_values = _DeferredFilterValues(
                    isovar_result, OrderedDict.items(filter_values))
        else:
            filter_values = _DeferredFilterValues(
                isovar_result, existing.items() if existing else ())
        for boolean_filter_name in effective_flags:
            if boolean_filter_name.startswith("not_"):
                boolean_field_name = boolean_filter_name[4:]
                negate = True
            else:
                boolean_field_name = boolean_filter_name
                negate = False
            if not _has_property_without_eval(isovar_result, boolean_field_name):
                raise ValueError(
                    "IsovarResult does not have field name '%s'" % boolean_field_name)
            if boolean_field_name in _PREDICTED_EFFECT_FILTER_FIELDS:
                filter_values._set_deferred(
                    boolean_filter_name, ("bool", boolean_field_name, negate))
            else:
                filter_values[boolean_filter_name] = _evaluate_single_boolean_filter(
                    isovar_result, boolean_filter_name, boolean_field_name, negate)
        for name, threshold in filter_thresholds.items():
            parts = name.split("_")
            min_or_max = parts[0]
            field_name = "_".join(parts[1:])
            if min_or_max not in ("min", "max"):
                raise ValueError(
                    "Invalid filter '%s', must start with 'min' or 'max'" % name)
            if not _has_property_without_eval(isovar_result, field_name):
                raise ValueError(
                    "Invalid filter '%s' IsovarResult does not have property '%s'" % (
                        name,
                        field_name))
            if field_name in _PREDICTED_EFFECT_FILTER_FIELDS:
                filter_values._set_deferred(
                    name, ("threshold", field_name, min_or_max, threshold))
            else:
                filter_values[name] = _evaluate_single_threshold_filter(
                    isovar_result, field_name, min_or_max, threshold)
        if not filter_values._pending:
            filter_values = OrderedDict(OrderedDict.items(filter_values))
        return isovar_result.clone_with_updates(filter_values=filter_values)

    filter_values = OrderedDict(isovar_result.filter_values.items())
    new_filter_values = evaluate_filters(
        isovar_result,
        filter_thresholds=filter_thresholds,
        filter_flags=filter_flags)
    filter_values.update(new_filter_values)
    return isovar_result.clone_with_updates(filter_values=filter_values)
