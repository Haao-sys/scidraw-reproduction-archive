"""Typography and spacing for figures read at atlas width."""
import re

from matplotlib.ticker import AutoLocator


_NUMBER = re.compile(r"(?:[pP]\s*[=<>]\s*)?[+\-−]?(?:\d[\d,.]*|\.\d+)(?:[eE][+\-−]?\d+)?%?")
_SHORT_CATEGORY = re.compile(r"(?:APP|AG|C)\d*")


def _text(text, floor, *, bold=False):
    if not text.get_visible() or not text.get_text().strip():
        return
    text.set_fontsize(max(text.get_fontsize(), floor))
    if bold:
        text.set_fontweight("bold")


def _tick_labels(axis, scale, dense):
    locator = axis.get_major_locator()
    labels = axis.get_ticklabels()
    if dense and isinstance(locator, AutoLocator) and len(labels) > 7:
        locator.set_params(nbins=5)
        labels = axis.get_ticklabels()
    categorical = [label.get_text().strip() for label in labels if label.get_visible()]
    long_labels = sum(len(label) > 13 or "\n" in label for label in categorical)
    floor = (9.1 if long_labels or len(categorical) > 18 else 9.8) * scale
    for tick in labels:
        label = tick.get_text().strip()
        _text(tick, floor, bold=bool(_NUMBER.fullmatch(label) or _SHORT_CATEGORY.fullmatch(label)))
    _text(axis.get_offset_text(), floor, bold=True)
    axis.set_tick_params(pad=2.8)


def compact_typography(fig):
    """Enlarge reading text before constrained layout allocates the panel space."""
    scale = min(1.19,max(1.0,1.0 + .07*(fig.get_figwidth()-9.0)))
    main_axes = [axis for axis in fig.axes if axis.get_label() != "<colorbar>" and axis.axison]
    engine = fig.get_layout_engine()
    if engine and type(engine).__name__ == "ConstrainedLayoutEngine":
        engine.set(w_pad=.032, h_pad=.030)
    for axis in fig.axes:
        dense = len(main_axes) >= 4 and axis.get_label() != "<colorbar>"
        _tick_labels(axis.xaxis, scale, dense)
        _tick_labels(axis.yaxis, scale, dense)
        _text(axis.xaxis.label, 10.8*scale, bold=True)
        _text(axis.yaxis.label, 10.8*scale, bold=True)
        for title in (axis.title, axis._left_title, axis._right_title):
            _text(title, 10.9*scale, bold=True)
        legend = axis.get_legend()
        if legend is not None:
            _text(legend.get_title(),10.0*scale,bold=True)
            for label in legend.get_texts():
                _text(label,9.6*scale)
        for label in axis.texts:
            value = label.get_text().strip()
            numeric = bool(_NUMBER.fullmatch(value))
            marker_label = axis.images and numeric and label.get_transform() is axis.transData
            if marker_label:
                rows,cols = axis.images[0].get_array().shape[:2]
                cap = 9.3 if rows > 18 or cols > 10 else 10.4
                _text(label,cap*scale,bold=True)
            else:
                _text(label,(10.0 if numeric else 9.1)*scale,bold=numeric)
    for label in fig.texts:
        _text(label,11.2*scale,bold=True)
