# Benchmark bootstrap implementaion in DREAM against AUG experimental data
import matplotlib.pyplot as plt

from DREAM.Settings.Equations.EquationException import EquationException

import AUG_data
import generate

s = 10
params = {
    "legend.fontsize":  s,
    "axes.labelsize":   s,
    "axes.titlesize":   s,
    "xtick.labelsize":  s,
    "ytick.labelsize":  s,
    "font.size":        s,
    "text.usetex":      True,
    "font.family":      "serif",
    "font.serif":       "cm"
}
plt.rcParams.update(params)

LABELS = {
    "Zeff": (r"$Z_{\rm eff}$", ""),
    "ne": (r"$n_e$", "[$10^{19}$ m$^{-3}$]"),
    "ni": (r"$n_i$", "[$10^{19}$ m$^{-3}$]"),
}


def compare_bootstrap_current(shotnumber, time, Zimp, ax, free="Zeff", plot_exp=True, **kwargs):
    """
    Set up and run DREAM simulation with input data from experiment and compare bootstrap currents.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    str free:       Don't fix one of 'Zeff', 'ne', 'ni'.
    """
    # bootstrap current from simulation
    do = generate.run_simulation(shotnumber, time, Zimp, free)
    r_sim = do.grid.r
    jbs_sim = do.eqsys.j_bs.data[-1,:] * do.grid.FSA_BOverBmin2
    ax.plot(r_sim, jbs_sim * 1e-3, label="DREAM" if plot_exp else None, **kwargs, zorder=1)

    # bootstrap current from experiment
    if plot_exp:
        idf = AUG_data.IDF(shotnumber, time)
        profile_data = idf.load()
        r_exp = profile_data["radius"]
        jbs_exp = profile_data["bootstrap_current"]
        ax.plot(r_exp, jbs_exp * 1e-3, c="b", label="IDA", zorder=2)


def plot_ion_densities(shotnumber, time, Zimp, ax, free="Zeff"):
    """
    Plots the two ion densities for the fully ionised deuterium and impurity species.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    str free:       Don't fix one of 'Zeff', 'ne', 'ni'.    
    """
    # load experimental data
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()

    # calculate ion densites based of free profile
    nD, nZ = generate.get_ion_densities(free, profile_data, Zimp)

    # plot profiles
    r = profile_data["radius"]
    ax.plot(r, nD, c="m", label="deuterium")
    ax.plot(r, nZ, c="c", label="impurity")


def compare_free_profile(shotnumber, time, Zimp, ax, free="Zeff", plot_exp=True, **kwargs):
    """
    Compare free profiles ('Zeff', 'ne', or 'ni') depending on ion density configuration.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    str free:       Don't fix one of 'Zeff', 'ne', 'ni'.    
    bool plot_exp:  If True, plot the experimental reference data.
    """
    # load simulation
    do = generate.run_simulation(shotnumber, time, Zimp, free, verbose=False)

    # load relevant experimental data
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()

    match free:
        case "Zeff":
            y_sim = do.other.fluid.Zeff.data[-1,:]
            y_exp = profile_data["effective_charge"]

        case "ne":
            y_sim = do.eqsys.n_cold.data[1,:]
            y_exp = profile_data["electron_density"]

        case "ni":
            y_sim = do.eqsys.N_i.data[1,:,:].sum(axis=0)
            y_exp = profile_data["ion_density"]

    r_sim = do.grid.r
    r_exp = profile_data["radius"]

    # plot profiles from both simulation and experiment
    ax.plot(r_sim, y_sim, label="DREAM" if plot_exp else None, **kwargs, zorder=1)
    if plot_exp:
        ax.plot(r_exp, y_exp, c='b', label="IDA", zorder=2)





def main():
    
    import argparse
    
    parser = argparse.ArgumentParser(description="Benchmark DREAM bootstrap implementation with AUG data")
    parser.add_argument(dest="shotnumber", type=int, help="AUG shot to load experimental data of")
    parser.add_argument(dest="time", type=float, help="Time at which to load input data")
    parser.add_argument("--Zimp", type=int, default=6, help="Charge number of single impurity species (fully ionised)")
    parser.add_argument("--free", type=str, default="Zeff", help="Don't fix one of 'Zeff'. 'ne', and 'ni")
    parser.add_argument("--scan_Zimp", action="store_true", help="Plot scan in impurity species and compare with experimental data")
    args = parser.parse_args()
    
    assert args.free in {"Zeff", "ne", "ni"}
    assert args.Zimp > 1

    fig, ax = plt.subplots(sharex=True)
    
    if args.scan_Zimp:

        # colour based on impurity charge number
        norm = plt.Normalize(0, args.Zimp)
        cmap = plt.get_cmap("Reds")

        # obtain DREAM simulations with different impurity species and plot bootstrap current
        for Zimp in range(2, 1+args.Zimp):
            colour = cmap(norm(Zimp))
            try:
                compare_bootstrap_current(args.shotnumber, args.time, Zimp, ax, args.free, plot_exp=(Zimp==2), c=colour)
            except EquationException:
                continue
    else:
        # obtain DREAM simulation and plot bootstrap current
        compare_bootstrap_current(args.shotnumber, args.time, args.Zimp, ax, args.free)
     
    ax.set_title(f"AUG {args.shotnumber} @{args.time}s")
    ax.legend()
    ax.set_ylabel(r"$\langle j_{\rm bs} B\rangle / B_{\rm min}$ [kA]")
    ax.set_xlabel(r"$r$ [m]")

    plt.show()



if __name__ == "__main__":
    main()
