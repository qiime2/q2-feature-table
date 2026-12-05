# ----------------------------------------------------------------------------
# Copyright (c) 2016-2026, QIIME 2 development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import biom
import qiime2
import numpy as np


def _collapse_factory(function):
    def collapse_f(table, axis):
        # axis is always the transpose of the original collapse axis
        return np.array([function(x) for x in table.iter_data(axis=axis)])
    return collapse_f


_mode_lookup = {
    'sum': _collapse_factory(np.sum),
    'median-ceiling': _collapse_factory(lambda x: np.ceil(np.median(x))),
    'mean-ceiling': _collapse_factory(lambda x: np.ceil(np.mean(x)))
}


def group(table: biom.Table, axis: str,
          metadata: qiime2.CategoricalMetadataColumn, mode: str,
          missing_values: str = 'error') -> biom.Table:
    if table.is_empty():
        raise ValueError("Cannot group an empty table.")

    if missing_values not in ('error', 'drop'):
        raise ValueError("missing_values must be 'error' or 'drop'.")

    if axis == 'feature':
        biom_axis = 'observation'
    else:
        biom_axis = axis

    ids = table.ids(axis=biom_axis)
    metadata = metadata.filter_ids(ids)

    # Check for empty values only after filtering down to relevant IDs.
    missing = metadata.get_ids(where_values_missing=True)
    if missing:
        if missing_values == 'error':
            raise ValueError("There are missing metadata column value(s) for "
                             "these %s ID(s): %s" %
                             (axis, ', '.join(repr(e) for e in sorted(missing))))
        keep = [id_ for id_ in ids if id_ not in missing]
        if not keep:
            raise ValueError("Cannot group a table with no remaining %s IDs."
                             % axis)
        table = table.filter(keep, axis=biom_axis, inplace=False)
        metadata = metadata.filter_ids(keep)

    grouped_table = table.collapse(
        lambda axis_id, _: metadata.get_value(axis_id),
        collapse_f=_mode_lookup[mode],
        axis=biom_axis,
        norm=False,
        include_collapsed_metadata=False)
    # Reorder axis by first unique appearance of each group value in metadata
    # (makes it stable for identity mappings and easier to test)
    # TODO use CategoricalMetadataColumn API for retrieving categories/groups,
    # when the API exists.
    series = metadata.to_series()
    return grouped_table.sort_order(series.unique(), axis=biom_axis)
