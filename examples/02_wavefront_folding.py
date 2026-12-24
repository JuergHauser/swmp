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
    # How wavefronts fold

    A wave that passes through a slow region is delayed in the middle, and its
    sides bend inwards. If the delay is strong enough the sides cross, and the
    wavefront **folds over itself**. A receiver behind the fold is then swept by
    the same wavefront three times. This is **multipathing**.

    pyswmp tracks the whole wavefront, folds included, so it finds the later
    arrivals as well as the first one.

    We use the simplest setting that shows this: a flat 1000 km × 800 km region
    with one slow, round anomaly between a source and a line of receivers.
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

    `coordinate_system=1` selects flat, Cartesian geometry with positions in km.
    `extract_wavefronts=True` keeps every `wavefront_interval`-th wavefront.
    """)
    return


@app.cell
def _(np, pyswmp):
    BACKGROUND = 3.5  # km/s
    SOURCE = np.array([[100.0, 400.0]])
    receiver_y = np.arange(100.0, 701.0, 10.0)
    receivers = np.column_stack([np.full_like(receiver_y, 900.0), receiver_y])

    def run(strength, width, **options):
        """Trace one source through an anomaly that is `strength` percent slow."""
        model = pyswmp.create_constant_velocity_model(
            nx=101, ny=81, x0=0.0, y0=0.0, dx=10.0, dy=10.0, velocity=BACKGROUND
        )
        model = pyswmp.add_gaussian_anomaly(
            model,
            cx=400.0,
            cy=400.0,
            sigma_x=width,
            sigma_y=width,
            amplitude=-BACKGROUND * strength / 100,
        )
        settings = pyswmp.TrackerOptions(coordinate_system=1, dt=2.0, max_iterations=420, **options)
        return model, pyswmp.WaveFrontTracker(model, settings).forward(SOURCE, receivers)

    return receiver_y, receivers, run


@app.cell(hide_code=True)
def _(mo):
    strength = mo.ui.slider(0, 40, step=5, value=30, label="Slower by (%)", show_value=True)
    width = mo.ui.slider(40, 120, step=10, value=80, label="Width σ (km)", show_value=True)
    mo.vstack(
        [
            mo.md("Change the anomaly and the figures below follow. (Needs a live notebook.)"),
            mo.hstack([strength, width], justify="start", gap=2),
        ]
    )
    return strength, width


@app.cell
def _(run, strength, width):
    model, result = run(
        strength.value,
        width.value,
        extract_raypaths=True,
        extract_wavefronts=True,
        wavefront_interval=10,
    )
    return model, result


@app.cell(hide_code=True)
def _(np, plt):
    # One colour per arrival number, used in every figure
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

    def draw_model(ax, model):
        """Draw the velocity model in greys, slow is dark."""
        x = model.x0 + model.dx * np.arange(model.nx)
        y = model.y0 + model.dy * np.arange(model.ny)
        image = ax.pcolormesh(
            x, y, model.velocities.T, cmap="Greys_r", vmin=1.5, vmax=3.7, shading="gouraud"
        )
        ax.set_aspect("equal")
        return image

    def reversed_part(wavefront, source):
        """Return the wavefront with all but its reversed part blanked out.

        Seen from the source, the direction to the points of a simple wavefront
        turns steadily one way. Between the two cusps of a fold it turns back.
        """
        offset = wavefront - source
        angle = np.unwrap(np.arctan2(offset[:, 1], offset[:, 0]))
        turn = np.diff(angle) * np.sign(angle[-1] - angle[0])
        part = np.full_like(wavefront, np.nan)
        for i in np.flatnonzero(turn < 0):
            part[i : i + 2] = wavefront[i : i + 2]
        return part

    return ARRIVAL_COLORS, ARRIVAL_NAMES, INK, MUTED, draw_model, reversed_part


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Watch the wavefront fold

    Each line is the wavefront at one moment, 20 s apart. The part drawn in green
    has been **turned back to front** by the anomaly: its two ends are the sharp
    corners, or cusps, where the fold starts. The coloured lines are the rays that
    connect the source with one receiver.
    """)
    return


@app.cell(hide_code=True)
def _(
    ARRIVAL_COLORS,
    ARRIVAL_NAMES,
    INK,
    draw_model,
    model,
    plt,
    receivers,
    result,
    reversed_part,
):
    RECEIVER = 34  # 1-based, 30 km off the axis

    fig_overview, _ax = plt.subplots(figsize=(9, 6.6), layout="constrained")
    _image = draw_model(_ax, model)
    for _wavefront in result.wavefronts[1]:
        _ax.plot(*_wavefront.T, color=INK, lw=0.7, alpha=0.6)
        _ax.plot(*reversed_part(_wavefront, [100.0, 400.0]).T, color=ARRIVAL_COLORS[3], lw=2)
    _rays = {ray["arrival"]: ray["path"] for ray in result.raypaths if ray["receiver"] == RECEIVER}
    for _number in sorted(_rays.keys() & ARRIVAL_COLORS.keys()):
        _ax.plot(
            *_rays[_number].T,
            color=ARRIVAL_COLORS[_number],
            lw=2,
            ls="--",
            label=f"{ARRIVAL_NAMES[_number]}, ray",
        )
    _ax.plot(100, 400, "*", ms=15, color=INK, mec="white", ls="none", label="Source")
    _ax.plot(
        *receivers[RECEIVER - 1], "v", ms=10, color=INK, mec="white", ls="none", label="Receiver"
    )
    _ax.set(xlim=(0, 1000), ylim=(0, 800), xlabel="x (km)", ylabel="y (km)")
    fig_overview.legend(loc="outside upper left", ncols=5)
    fig_overview.colorbar(_image, ax=_ax, label="Velocity (km/s)", shrink=0.7)
    fig_overview
    return (RECEIVER,)


@app.cell(hide_code=True)
def _(ARRIVAL_NAMES, RECEIVER, mo, result):
    _rows = [
        f"| {ARRIVAL_NAMES.get(int(n), n)} | {t:.1f} | {a:.1f} |"
        for r, n, t, a in zip(
            result.receiver_ids,
            result.arrival_numbers,
            result.travel_times,
            result.azimuths,
            strict=True,
        )
        if r == RECEIVER
    ]
    mo.md(
        "**At the marked receiver**\n\n"
        "| | Travel time (s) | Travel direction (° from north) |\n|---|---|---|\n"
        + "\n".join(_rows)
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## The same wavefront at four moments

    Right behind the anomaly the wavefront is only dented. Further on the dent
    closes, the sides cross, and the fold opens like a bow tie. It keeps growing
    with distance, so receivers further away are more likely to see it.
    """)
    return


@app.cell(hide_code=True)
def _(ARRIVAL_COLORS, INK, np, plt, result, reversed_part):
    _times = result.wavefront_times[1]
    fig_snapshots, _axes = plt.subplots(1, 4, figsize=(10, 4), sharey=True, layout="constrained")
    for _ax, _target in zip(_axes, (138, 178, 218, 258), strict=True):
        for _i in np.flatnonzero(np.isclose(_times, _target)):
            _wavefront = result.wavefronts[1][_i]
            _ax.plot(*_wavefront.T, color=INK, lw=1.5)
            _ax.plot(*reversed_part(_wavefront, [100.0, 400.0]).T, color=ARRIVAL_COLORS[3], lw=2.5)
        _front = 100 + 3.5 * _target
        _ax.set(
            xlim=(_front - 130, _front + 20),
            ylim=(200, 600),
            title=f"{_target} s",
            xlabel="x (km)",
            aspect="equal",
        )
    _axes[0].set_ylabel("y (km)")
    fig_snapshots
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## What the receivers record

    Along the line of receivers at x = 900 km, the fold shows up as a **bow tie**
    in the travel times. Outside it there is one arrival. Inside there are three:

    - the **first** and **second** went around the two sides of the anomaly,
    - the **third** went through its slow core.

    On the axis the two sides are equally long, so the first two arrive together.
    That is also where the first-arrival curve has a kink. A method that only
    computes first arrivals sees the kink, but not the two branches that cause it.
    """)
    return


@app.cell(hide_code=True)
def _(ARRIVAL_COLORS, ARRIVAL_NAMES, plt, receiver_y, result):
    fig_times, _ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
    for _number, _color in ARRIVAL_COLORS.items():
        _pick = result.arrival_numbers == _number
        if _pick.any():
            _ax.plot(
                receiver_y[result.receiver_ids[_pick] - 1],
                result.travel_times[_pick],
                "o",
                ms=5,
                color=_color,
                label=ARRIVAL_NAMES[_number],
            )
    _ax.set(xlabel="Receiver position y (km)", ylabel="Travel time (s)")
    _ax.grid(axis="y", color="#dddddd", lw=0.6)
    _ax.set_axisbelow(True)
    fig_times.legend(loc="outside upper left", ncols=3)
    fig_times
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## How slow is slow enough?

    There is a threshold: below a certain strength nothing happens, above it the
    fold widens steadily. Small anomalies fold the wavefront more easily than wide
    ones, because they act like a stronger lens and focus closer.

    The curves show how much of the receiver line records more than one arrival.
    They do not depend on the sliders.
    """)
    return


@app.cell
def _(np, receiver_y, run):
    strengths = np.arange(0, 41, 5)
    widths = (40, 80, 120)

    def multipath_share(strength, width):
        """Percentage of receivers with more than one arrival."""
        _, swept = run(strength, width)
        return 100 * np.mean(np.bincount(swept.receiver_ids, minlength=len(receiver_y) + 1)[1:] > 1)

    shares = {w: [multipath_share(s, w) for s in strengths] for w in widths}
    return shares, strengths


@app.cell(hide_code=True)
def _(INK, plt, shares, strengths):
    fig_threshold, _ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
    # One hue, light to dark, because width is a quantity
    for (_width, _share), _color in zip(
        shares.items(), ("#8dbdf2", "#257de0", "#123f73"), strict=True
    ):
        _ax.plot(strengths, _share, "o-", ms=5, lw=2, color=_color)
        _ax.annotate(
            f"σ = {_width} km",
            (strengths[-1], _share[-1]),
            xytext=(8, 0),
            textcoords="offset points",
            va="center",
            color=INK,
        )
    _ax.set(
        xlabel="Strength of the anomaly (% slower than the background)",
        ylabel="Receivers with several arrivals (%)",
        ylim=(-3, 105),
        xlim=(0, 45),
    )
    _ax.grid(axis="y", color="#dddddd", lw=0.6)
    _ax.set_axisbelow(True)
    fig_threshold
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Take away

    - A strong enough slow anomaly folds the wavefront, and a folded wavefront
      passes a receiver three times.
    - The first arrival avoids the slow core; the **third arrival travels through
      it**. Later arrivals therefore carry information the first one lacks.
    - Whether folding happens depends on strength, width and distance.

    ```python
    options = pyswmp.TrackerOptions(extract_wavefronts=True, wavefront_interval=10)
    result = pyswmp.WaveFrontTracker(model, options).forward(sources, receivers)
    result.wavefronts[1]        # wavefront segments of source 1
    result.wavefront_times[1]   # travel time of each segment
    ```
    """)
    return


if __name__ == "__main__":
    app.run()
