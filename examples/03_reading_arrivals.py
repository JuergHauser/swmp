import marimo

__generated_with = "0.26.1"
app = marimo.App()


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Reading the arrivals

    When a wavefront folds, one receiver records several arrivals from the same
    source. pyswmp describes each of them with three numbers:

    | | Result field | Tells you |
    |---|---|---|
    | **When** | `travel_times` | how long the wave took |
    | **From where** | `azimuths` | the direction it travels in at the receiver |
    | **How strong** | `spreading_factors` | how far neighbouring rays have spread apart |

    This notebook compares all three with what you would expect if the wave had
    followed the **great circle**, the shortest path between source and receiver.
    """)
    return


@app.cell
def _():
    import matplotlib.pyplot as plt
    import numpy as np

    import pyswmp

    return np, plt, pyswmp


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## The experiment

    A slow anomaly, 30 % below the background, lies between a source in the west
    and a line of receivers in the east. Two options matter here:

    - `computation_mode=2` switches on the spreading factors.
    - `n_bichar_nodes=300` and `dt=2.0` are finer than the defaults (75 and 5.0).
      Travel times change by less than a second, but direction and strength describe
      the *shape* of the wavefront. In this example the defaults put later arrivals
      off by up to about 1° and 20 %; the finer settings stay within 0.1° and 3 %.
    """)
    return


@app.cell
def _(np, pyswmp):
    BACKGROUND = 3.5  # km/s
    EARTH_RADIUS = 6371.0  # km
    NODES = 300
    SOURCE = (116.0, -30.0)

    model = pyswmp.create_constant_velocity_model(
        nx=91, ny=71, x0=108.0, y0=-47.0, dx=0.5, dy=0.5, velocity=BACKGROUND
    )
    model = pyswmp.add_gaussian_anomaly(
        model, cx=128.0, cy=-31.0, sigma_x=2.5, sigma_y=2.5, amplitude=-0.3 * BACKGROUND
    )

    latitudes = np.arange(-43.0, -17.9, 0.5)
    receivers = np.column_stack([np.full_like(latitudes, 146.0), latitudes])

    options = pyswmp.TrackerOptions(
        computation_mode=2,
        n_bichar_nodes=NODES,
        dt=2.0,
        max_iterations=700,
        extract_raypaths=True,
    )
    result = pyswmp.WaveFrontTracker(model, options).forward(np.array([SOURCE]), receivers)
    return (
        BACKGROUND,
        EARTH_RADIUS,
        NODES,
        SOURCE,
        latitudes,
        model,
        receivers,
        result,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## What the great circle predicts

    In a uniform model, for a receiver at angular distance $\Delta$:

    - the travel time is $R\,\Delta / v$,
    - the wave travels along the great circle,
    - neighbouring rays, which leave the source $2\pi/n$ apart, are separated by
      $R\,\sin\Delta \cdot 2\pi/n$.

    The spreading factor is this separation in km, so it depends on the number of
    nodes $n$. Only its **ratio** to the uniform value has a meaning. Energy
    between two rays stays between them, so a tube half as wide carries an
    amplitude $\sqrt{2}$ times as large:

    $$\text{relative amplitude} = \sqrt{\text{uniform separation} / \text{spreading factor}}$$
    """)
    return


@app.cell
def _(BACKGROUND, EARTH_RADIUS, NODES, SOURCE, np, receivers, result):
    def great_circle(start, end):
        """Return the angular distance (rad) and the direction of travel at the end (deg)."""
        lon1, lat1 = np.radians(start)
        lon2, lat2 = np.radians(end).T
        dlon = lon2 - lon1
        east = np.cos(lat1) * np.sin(dlon)
        north = np.sin(lat2) * np.cos(lat1) * np.cos(dlon) - np.cos(lat2) * np.sin(lat1)
        along = np.sin(lat1) * np.sin(lat2) + np.cos(lat1) * np.cos(lat2) * np.cos(dlon)
        return np.arctan2(np.hypot(east, north), along), np.degrees(np.arctan2(east, north)) % 360

    distance, direction = great_circle(SOURCE, receivers[result.receiver_ids - 1])

    delay = result.travel_times - EARTH_RADIUS * distance / BACKGROUND
    deviation = (result.azimuths - direction + 180) % 360 - 180
    uniform_separation = EARTH_RADIUS * np.sin(distance) * 2 * np.pi / NODES
    amplitude = np.sqrt(uniform_separation / result.spreading_factors)
    return amplitude, delay, deviation


@app.cell(hide_code=True)
def _(plt):
    # Same colours as in the notebook on wavefront folding
    ARRIVAL_COLORS = {1: "#257de0", 2: "#f47230", 3: "#00b894"}
    ARRIVAL_NAMES = {1: "First arrival", 2: "Second arrival", 3: "Third arrival"}
    INK = "#191919"
    MUTED = "#666666"

    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.titlelocation": "left",
            "axes.titlesize": 11,
            "legend.frameon": False,
        }
    )
    return ARRIVAL_COLORS, ARRIVAL_NAMES, INK, MUTED


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## One receiver, three waves

    The great circle runs through the slow anomaly. None of the three waves
    follows it exactly: two take a detour around the sides, one goes through the
    middle.
    """)
    return


@app.cell(hide_code=True)
def _(
    ARRIVAL_COLORS,
    ARRIVAL_NAMES,
    INK,
    MUTED,
    SOURCE,
    latitudes,
    model,
    np,
    plt,
    receivers,
    result,
):
    RECEIVER = int(np.argmin(np.abs(latitudes + 30.0))) + 1  # 1-based, at 30° S

    # Points on the great circle, by interpolating between unit vectors
    _lon, _lat = np.radians([SOURCE, receivers[RECEIVER - 1]]).T
    _ends = np.column_stack(
        [np.cos(_lat) * np.cos(_lon), np.cos(_lat) * np.sin(_lon), np.sin(_lat)]
    )
    _s = np.linspace(0, 1, 100)[:, None]
    _x, _y, _z = ((1 - _s) * _ends[0] + _s * _ends[1]).T

    fig_map, _ax = plt.subplots(figsize=(9, 6), layout="constrained")
    _image = _ax.pcolormesh(
        model.x0 + model.dx * np.arange(model.nx),
        model.y0 + model.dy * np.arange(model.ny),
        model.velocities.T,
        cmap="Greys_r",
        vmin=1.5,
        vmax=3.7,
        shading="gouraud",
    )
    _ax.plot(
        np.degrees(np.arctan2(_y, _x)),
        np.degrees(np.arctan2(_z, np.hypot(_x, _y))),
        color=INK,
        lw=1.2,
        ls=":",
        label="Great circle",
    )
    _rays = {ray["arrival"]: ray["path"] for ray in result.raypaths if ray["receiver"] == RECEIVER}
    for _number in sorted(_rays):
        _ax.plot(
            *_rays[_number].T, color=ARRIVAL_COLORS[_number], lw=2, label=ARRIVAL_NAMES[_number]
        )
    _ax.plot(*receivers.T, "|", ms=5, color=MUTED)
    _ax.plot(*SOURCE, "*", ms=15, color=INK, mec="white", ls="none", label="Source")
    _ax.plot(
        *receivers[RECEIVER - 1], "v", ms=10, color=INK, mec="white", ls="none", label="Receiver"
    )
    _ax.set(
        xlim=(112, 150),
        ylim=(-45, -16),
        xlabel="Longitude (°)",
        ylabel="Latitude (°)",
        aspect=1 / np.cos(np.radians(30)),
    )
    fig_map.legend(loc="outside upper left", ncols=6, columnspacing=1.2, handletextpad=0.5)
    fig_map.colorbar(_image, ax=_ax, label="Velocity (km/s)", shrink=0.7)
    fig_map
    return (RECEIVER,)


@app.cell(hide_code=True)
def _(ARRIVAL_NAMES, RECEIVER, amplitude, delay, deviation, mo, np, result):
    _rows = [
        f"| {ARRIVAL_NAMES[int(result.arrival_numbers[i])]} | {result.travel_times[i]:.1f} "
        f"| {delay[i]:+.1f} | {result.azimuths[i]:.1f} | {deviation[i]:+.1f} "
        f"| {amplitude[i]:.2f} |"
        for i in np.flatnonzero(result.receiver_ids == RECEIVER)
    ]
    mo.md(
        "**At the marked receiver**\n\n"
        "| | Travel time (s) | Delay (s) | Direction (°) | Off the great circle (°) "
        "| Relative amplitude |\n|---|---|---|---|---|---|\n"
        + "\n".join(_rows)
        + "\n\nDelay and amplitude are relative to a uniform model without the anomaly."
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## All receivers

    The same three quantities along the whole line of receivers. In each panel the
    dotted line is what the great circle predicts.
    """)
    return


@app.cell(hide_code=True)
def _(
    ARRIVAL_COLORS,
    ARRIVAL_NAMES,
    MUTED,
    amplitude,
    delay,
    deviation,
    plt,
    receivers,
    result,
):
    fig_profiles, _axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True, layout="constrained")
    _panels = (
        ("When: delay (s)", delay, 0),
        ("From where: degrees off the great circle", deviation, 0),
        ("How strong: relative amplitude", amplitude, 1),
    )
    for _ax, (_title, _values, _expected) in zip(_axes, _panels, strict=True):
        _ax.axhline(_expected, color=MUTED, lw=1.2, ls=":")
        for _number, _color in ARRIVAL_COLORS.items():
            _pick = result.arrival_numbers == _number
            _ax.plot(
                receivers[result.receiver_ids[_pick] - 1, 1],
                _values[_pick],
                "o",
                ms=5,
                color=_color,
                label=ARRIVAL_NAMES[_number],
            )
        _ax.set_title(_title)
        _ax.grid(axis="y", color="#dddddd", lw=0.6)
        _ax.set_axisbelow(True)
    _axes[-1].set_xlabel("Receiver latitude (°)")
    _handles, _labels = _axes[0].get_legend_handles_labels()
    fig_profiles.legend(_handles, _labels, loc="outside upper left", ncols=3)
    fig_profiles
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    **When.** Every arrival is late, by up to 70 s. The first arrival is the least
    delayed because it avoids the slow core as far as it can.

    **From where.** Positive values mean that the wave travels in a direction
    turned clockwise from the great circle. Waves reach the receivers up to 12° off
    it, and in the fold the first two come from opposite sides. The three arrivals
    together form one continuous, S-shaped curve: it is one wavefront, and the
    arrival number only says in which order its parts pass.

    **How strong.** The first arrival is weaker than without the anomaly, because
    its rays have been spread apart. The third is the strongest: the slow core has
    focused it like a lens. At the edges of the fold the second and third arrivals
    merge and their rays touch. This is a **caustic**, where ray theory predicts an
    infinite amplitude, so do not trust the values right next to it.

    ## Take away

    - The first arrival is not the strongest one here. The largest wave in a
      recording may be a later arrival.
    - Assuming that waves follow the great circle can be wrong by more than 10° in
      direction and by about a minute in time.
    - Direction separates arrivals that are only seconds apart, which is why
      recordings from an array of stations help to tell them apart.
    - Refine `n_bichar_nodes` and `dt` when you need direction or strength.
    """)
    return


if __name__ == "__main__":
    app.run()
