import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider


def step_profile(
    r,
    min_upper_stepsize,
    max_upper_stepsize,
    max_step_b_coeff,
    dist_at_min_upper_stepsize,
    dist_to_observer,
):
    step_ratio = min_upper_stepsize / max_upper_stepsize

    c_coeff = 0.8 * 2 * step_ratio / (1 - step_ratio)

    arctanh_arg = 1 + c_coeff - (2 + c_coeff) * step_ratio

    if abs(arctanh_arg) >= 1:
        return np.full_like(r, max_upper_stepsize, dtype=float)

    a_coeff = max_step_b_coeff * np.arctanh(arctanh_arg) + dist_at_min_upper_stepsize / dist_to_observer

    return max_upper_stepsize * (np.tanh((r / dist_to_observer - a_coeff) / max_step_b_coeff) + 1.0 + c_coeff) / (2.0 + c_coeff)


# ============================================================
# Default values
# ============================================================

max_upper_stepsize = 100.0       
min_upper_stepsize = 0.1        
max_step_b_coeff = 0.004           
dist_at_min_upper_stepsize = 15.0  
dist_to_observer = 1e4             


# ============================================================
# r range
# ============================================================

r = np.linspace(0, 1500, 10000)


# ============================================================
# Figure
# ============================================================

fig, ax = plt.subplots(figsize=(10, 8))

plt.subplots_adjust(left = 0.10, right = 0.95, bottom = 0.43)

line, = ax.plot(r, 
                step_profile(r,
                             min_upper_stepsize,
                             max_upper_stepsize,
                             max_step_b_coeff,
                             dist_at_min_upper_stepsize,
                             dist_to_observer),
                linewidth = 2)

r_min = dist_at_min_upper_stepsize
y_min = min_upper_stepsize

r_min_point, = ax.plot(r_min,
                       y_min,
                       "o",
                       markersize=8,
                       color="red",
                       label=r"$r_{\min}$")

ax.legend()
ax.set_xlabel("r [M]")
ax.set_ylabel("Upper step size [M]")
ax.set_title("Upper step-size profile")
ax.grid(True, alpha=0.3)


# ============================================================
# Sliders
# ============================================================

ax_max = fig.add_axes((0.20, 0.32, 0.65, 0.03))
ax_min = fig.add_axes((0.20, 0.27, 0.65, 0.03))
ax_b = fig.add_axes((0.20, 0.22, 0.65, 0.03))
ax_dmin = fig.add_axes((0.20, 0.17, 0.65, 0.03))
ax_dobs = fig.add_axes((0.20, 0.12, 0.65, 0.03))

slider_max = Slider(
    ax_max,
    r"$s_{\text{max}}$ [M]",
    50,
    150,
    valinit=max_upper_stepsize,
)

slider_min = Slider(
    ax_min,
    r"$s_{\text{min}}$ [M]",
    0,
    10,
    valinit=min_upper_stepsize,
)

slider_b = Slider(
    ax_b,
    r"$b_{\text{coeff}}$ [-]",
    -0.00,
    0.008,
    valinit=max_step_b_coeff,
)

slider_dmin = Slider(
    ax_dmin,
    r"$r_{\text{min}}$ [M]",
    0,
    50,
    valinit=dist_at_min_upper_stepsize,
)

slider_dobs = Slider(
    ax_dobs,
    r"$r_{\mathrm{obs}}$ [M]",
    1e3,
    2e4,
    valinit=dist_to_observer,
)


# ============================================================
# Update
# ============================================================

def update(_):
    max_upper_stepsize = slider_max.val
    min_upper_stepsize = slider_min.val
    max_step_b_coeff = slider_b.val
    dist_at_min_upper_stepsize = slider_dmin.val
    dist_to_observer = slider_dobs.val

    if min_upper_stepsize >= max_upper_stepsize:
        line.set_ydata(np.full_like(r, np.nan))
        r_min_point.set_data([np.nan], [np.nan])

        ax.set_title(
            "Invalid: Min upper stepsize >= Max upper stepsize"
        )

        fig.canvas.draw_idle()
        return

    y = step_profile(
        r,
        min_upper_stepsize,
        max_upper_stepsize,
        max_step_b_coeff,
        dist_at_min_upper_stepsize,
        dist_to_observer,
    )

    line.set_ydata(y)

    # Update r_min point
    r_min_point.set_data(
        [dist_at_min_upper_stepsize],
        [min_upper_stepsize],
    )

    ax.relim()
    ax.autoscale_view()

    ax.set_title(
        f"Upper step-size profile   "
        f"(min/max = "
        f"{min_upper_stepsize / max_upper_stepsize:.4f})"
    )

    fig.canvas.draw_idle()


slider_max.on_changed(update)
slider_min.on_changed(update)
slider_b.on_changed(update)
slider_dmin.on_changed(update)
slider_dobs.on_changed(update)

plt.show()
