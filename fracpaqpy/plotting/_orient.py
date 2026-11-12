"""Shared helper: orient the Y axis of a map according to the data's convention."""


def orient_y_axis(ax, network=None):
    """Invert the Y axis for screen/image coordinates (Y down).

    Data loaded with ``y_is_north=True`` (geographic coordinates) keep an
    upright Y axis so that North is at the top of the map.  When no network is
    given, or the network predates the ``y_is_north`` attribute, the Y axis is
    inverted (the FracPaQ screen-coordinate default).
    """
    if network is not None and getattr(network, "y_is_north", False):
        return
    ax.invert_yaxis()
