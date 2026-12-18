"""
Electron density growth models in argon
=======================================

Compare the electron energy distribution function (EEDF) obtained with the
three electron density growth models of the two-term Boltzmann solver:
neglected, temporal, and spatial growth.

The calculation uses the Phelps argon cross sections at a reduced electric
field of 600 Td and a gas temperature of 300 K. The reference markers are
digitized from Figure 1 of `Hagelaar and Pitchford (2005)
<https://doi.org/10.1088/0963-0252/14/4/011>`_.

The argon mechanism is provided by the Cantera example data repository.
The digitized reference data are included below.

Requires: cantera >= 4.0, matplotlib, numpy

.. tags:: Python, plasma
"""

import cantera as ct
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter
import numpy as np

# %%
# Calculate the EEDFs
# -------------------
#
# Use a fresh phase for each growth model, with the same initial energy grid
# and physical conditions. The grid is adapted independently for each model.

models = ("none", "temporal", "spatial")
reduced_field = 600e-21  # V m^2 (600 Td)

# Supply the generated-grid parameters explicitly. Reusing gas.input_data
# would pass explicit energy levels and select a fixed grid instead.
params = {
    "type": "Boltzmann-two-term",
    "initial-max-energy-level": 150.0,
    "grid-cell-count": 3000,
    "energy-level-spacing": "quadratic",
    "energy-grid-adaptation": {
        "enabled": True,
        "min-decay-decades": 12.0,
        "max-decay-decades": 13.0,
        "update-factor": 0.1,
        "max-iterations": 1000,
        "Maxwellian-reset": True,
    },
}

solutions = {}
for model in models:
    gas = ct.Solution("example_data/argon-plasma-Phelps.yaml", "Argon_Phelps",
                      transport_model=None)
    gas.set_electron_energy_distribution_parameters({**params, "growth-model": model})

    # Use the same gas composition for all three models.
    gas.TPX = 300.0, ct.one_atm, "Ar:1, Electron:0.01"
    gas.reduced_electric_field = reduced_field
    gas.update_electron_energy_distribution()

    solutions[model] = (gas.electron_energy_levels, gas.electron_energy_distribution)
    print(f"{model:8s}: mean electron energy = {gas.mean_electron_energy:.4f} eV")

# %%
# Reference data
# --------------
#
# Data digitized from Figure 1 of Hagelaar and Pitchford (2005).
# Each pair contains electron energy [eV] and F0 [eV^-3/2].
# Values are retained as digitized, including the small negative energy
# at the first temporal point (a digitization artifact).

references = {
    "none": np.array([
        (0.4428044280442798, 0.021666729328291175),
        (2.942827433261865, 0.0216961308533031),
        (6.0667519393398415, 0.020363369750933905),
        (9.189572194973824, 0.017908045589893742),
        (11.686282448859405, 0.014751313429239013),
        (14.493839202731191, 0.011022588385020127),
        (16.521243017916465, 0.00878660814483728),
        (18.390739019609658, 0.006352123043875431),
        (21.351786585197527, 0.004034006382963119),
        (24.001435525577204, 0.002733691200218947),
        (27.116526028103184, 0.0015242855038068118),
        (31.16912515758575, 0.0008503623710448016),
        (35.22062003662431, 0.0004445011998250326),
        (41.29731022996016, 0.00016260799204186564),
        (45.037958609012534, 0.00009370017256587212),
        (49.40195636370329, 0.00004898723315679674),
        (53.92165343099816, 0.000024792928819917418),
        (58.91010481177132, 0.000012551140215675187),
        (68.57560894810943, 0.000003432330279359457),
        (76.68356783318458, 0.0000012570036232645844),
        (82.45272427786624, 6.162281214474454e-7),
        (89.31398441166459, 2.74158009712315e-7),
        (96.01954523285882, 1.259963491305503e-7),
        (101.94495311536657, 6.177315078100109e-8),
        (108.49481462395674, 2.932610419596988e-8),
        (115.66857763340728, 1.3049305999382337e-8),
    ]).T,
    "temporal": np.array([
        (-0.021532883658011315, 0.028103355579002644),
        (2.9466923098158695, 0.02724727853179656),
        (6.850217629358344, 0.02320445173628582),
        (9.970277258882323, 0.01734194591295692),
        (13.4006312631705, 0.011380473639405385),
        (15.270679390085679, 0.008499480585072598),
        (17.452678267431057, 0.006145590892769366),
        (19.634677144776443, 0.004443599469786561),
        (21.504173146469622, 0.0032124216904299667),
        (24.153269961627306, 0.0021072255219124025),
        (26.80071040111898, 0.0012536787617252604),
        (29.604402278436755, 0.0007459304361129848),
        (32.40864628097654, 0.0004585057569531677),
        (35.5248410339465, 0.00027285409057797237),
        (38.48478434909039, 0.00016236010993680715),
        (42.22377635247675, 0.00008485445010948336),
        (47.5219699827921, 0.000036511658395220426),
        (53.75491161395405, 0.000013357873219324163),
        (65.44395468892347, 0.0000023186758380503122),
        (71.98995132095962, 8.765038268196189e-7),
        (79.94110664298664, 3.1069199262840936e-7),
        (89.44980721627665, 8.223652239857151e-8),
        (98.0243119139421, 2.6447522599963643e-8),
        (105.81976792336503, 9.684090472715474e-9),
        (113.14867812019769, 4.037940145165944e-9),
        (118.76158312705321, 1.979374871684629e-9),
    ]).T,
    "spatial": np.array([
        (0.29317849288218767, 0.032016172982821896),
        (3.417102998960168, 0.03004946701636464),
        (7.007573317628445, 0.024767201146919725),
        (9.659430758896125, 0.019117338399174583),
        (12.777834012754088, 0.012958380452747756),
        (15.27123151530768, 0.008780652537763037),
        (17.91867195479936, 0.005223986462869025),
        (20.25471376908283, 0.0033164426264249685),
        (23.36980427160881, 0.0018492232843496303),
        (28.35439077582797, 0.0007454248407217965),
        (32.091174278326335, 0.00034202789311379804),
        (37.698558032961884, 0.00012108368896974958),
        (42.21549447414674, 0.00005207850854492584),
        (46.42048016490142, 0.000023136210207285084),
        (51.872164606932856, 0.000008460848867044863),
        (56.547008861609825, 0.000004012609132137592),
        (61.06449742801668, 0.00000178292944432602),
        (66.51783824571415, 7.188844511222508e-7),
        (71.34838181299521, 3.300459536418539e-7),
        (78.67342713327383, 1.095808366144241e-7),
        (83.66022213838102, 5.0313756377669265e-8),
        (87.86796845524566, 2.6302222923263372e-8),
        (91.91946333428425, 1.3748691199836846e-8),
        (100.49120740583966, 3.757591713973706e-9),
        (105.16715591096063, 1.901915950126545e-9),
    ]).T,
}

# %%
# Compare with Hagelaar and Pitchford
# -----------------------------------
#
# Use lines for Cantera and open markers for the digitized reference data.
# Colors and line styles distinguish the three growth models.

colors = ("#000000", "#0072B2", "#D55E00")
linestyles = ("-", "--", "-.")
markers = ("o", "s", "^")

style = {
    "font.family": "serif", "font.size": 9, "axes.labelsize": 10,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8,
    "axes.linewidth": 0.75, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "mathtext.fontset": "cm",
    "pdf.fonttype": 42, "ps.fonttype": 42,
}

with plt.rc_context(style):
    fig, ax = plt.subplots(figsize=(3.55, 3.15))
    cantera_handles = []
    reference_handles = []

    for model, color, linestyle, marker in zip(models, colors, linestyles, markers):
        energy, eedf = solutions[model]
        # Zero values cannot be represented on a logarithmic axis.
        line, = ax.plot(energy, np.where(eedf > 0, eedf, np.nan),
                        color=color, linestyle=linestyle, lw=1.7, label=model)
        cantera_handles.append(line)

        energy, eedf = references[model]
        ax.plot(energy, eedf, color=color, linestyle="none", marker=marker,
                ms=5, mfc="none", mew=0.75, markevery=max(1, len(energy) // 35),
                zorder=3)
        reference_handles.append(Line2D([0], [0], color=color, linestyle="none",
                                        marker=marker, ms=3.2, mfc="none", mew=0.75,
                                        label=model))

    ax.set(xlim=(0, 120), ylim=(1e-9, 1e-1), yscale="log",
           xlabel=r"Electron energy, $\epsilon$ [eV]",
           ylabel=r"$F_0$ [$\mathrm{eV}^{-3/2}$]")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=10))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(which="major", axis="y", linewidth=0.35, alpha=0.35)
    ax.grid(which="minor", axis="y", linewidth=0.20, alpha=0.18)
    ax.text(0.6, 0.92, r"Ar, $E/N = 600$ Td", transform=ax.transAxes,
            ha="left", va="top")

    legend_options = dict(loc="lower left", frameon=False, handlelength=2.2,
                          handletextpad=0.55, labelspacing=0.30, borderaxespad=0,
                          fontsize=8)
    legend = ax.legend(handles=cantera_handles, title="Cantera:",
                       bbox_to_anchor=(0.065, 0.35), title_fontsize=8, **legend_options)
    ax.add_artist(legend)
    ax.legend(handles=reference_handles, title="Hagelaar &\nPitchford (2005):",
              bbox_to_anchor=(0.065, 0.06), title_fontsize=7.5, **legend_options)
    fig.subplots_adjust(left=0.17, right=0.98, top=0.98, bottom=0.16)

    plt.show()
