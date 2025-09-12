# Benchmark bootstrap implementaion in DREAM against AUG experimental data
import matplotlib.pyplot as plt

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


def compare_bootstrap_current(shotnumber, time, Zimp, fix_Zeff, ax):
    """
    Set up and run DREAM simulation with input data from experiment and compare bootstrap currents.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    bool fix_Zeff:  If True, fixes effective charge from experiment, otherwise fixes ion density.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    """
    # bootstrap current from simulation
    do = generate.run_simulation(shotnumber, time, Zimp, fix_Zeff)
    r_sim = do.grid.r
    jbs_sim = do.eqsys.j_bs.data[-1,:] * do.grid.FSA_BOverBmin2
    ax.plot(r_sim, jbs_sim * 1e-3, c="r", label="DREAM")

    # bootstrap current from experiment
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()
    r_exp = profile_data["radius"]
    jbs_exp = profile_data["bootstrap_current"]
    ax.plot(r_exp, jbs_exp * 1e-3, c="b", label="IDA")


def compare_ion_density(shotnumber, time, Zimp, ax):
    """
    Compare ion density used in simulation (when fixing effective charge) with experimental data.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    """
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()
    
    # relevant profiles
    r = profile_data["radius"]
    ne = profile_data["electron_density"]
    ni = profile_data["ion_density"]
    Zeff = profile_data["effective_charge"]

    # ion density in simulation
    nD = ne * (Zimp - Zeff) / (Zimp - 1)
    nZ = ne * (Zeff - 1) / (Zimp * (Zimp - 1))         
    ni_sim = nD + nZ
    ax.plot(r, ni_sim * 1e-19, c="r")

    # ion density from experiment
    ni_exp = ni
    ax.plot(r, ni_exp * 1e-19, c="b")


def compare_effective_charge(shotnumber, time, Zimp, ax):
    """
    Compare effective charge used in simulation (when fixing ion density) with experimental data.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    plt.Axes ax:    Pyplot Axes object used for plotting.
    """
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()
    
    # relevant profiles
    r = profile_data["radius"]
    ne = profile_data["electron_density"]
    ni = profile_data["ion_density"]
    Zeff = profile_data["effective_charge"]

    # effective charge in simulation
    nD = (ne - ni) / (Zimp - 1)
    nZ = (Zimp * ni - ne) / (Zimp - 1)
    Zeff_sim = (nD + Zimp**2 * nZ) / ne
    ax.plot(r, Zeff_sim, c="r")

    # effective charge from experiment
    Zeff_exp = Zeff
    ax.plot(r, Zeff_exp, c="b")



def main():
    
    import argparse
    
    parser = argparse.ArgumentParser(description="Benchmark DREAM bootstrap implementation with AUG data")
    parser.add_argument(dest="shotnumber", type=int, help="AUG shot to load experimental data of")
    parser.add_argument(dest="time", type=float, help="Time at which to load input data")
    parser.add_argument("--Zimp", type=int, default=6, help="Charge number of single impurity species (fully ionised)")
    parser.add_argument("--fix_Zeff", action="store_true", help="Fix effective charge, not ion density, from experiment")
    args = parser.parse_args()

    fig, (ax1, ax2) = plt.subplots(nrows=2, sharex=True)

    # plot bootstrap current
    compare_bootstrap_current(args.shotnumber, args.time, args.Zimp, args.fix_Zeff, ax1)
    ax1.set_ylabel(r"$\langle j_{\rm bs}\rangle$ [kA]")
    ax2.set_xlabel(r"$r$ [m]")

    # plot either ion density or effective charge
    if args.fix_Zeff:
        compare_ion_density(args.shotnumber, args.time, args.Zimp, ax2)
        ax2.set_ylabel(r"$n_i$ [$10^{19}$ m$^{-3}$]")
    else:
        compare_effective_charge(args.shotnumber, args.time, args.Zimp, ax2)
        ax2.set_ylabel(r"$Z_{\rm eff}$")

    ax1.legend(loc="upper left")
    ax1.set_title(f"AUG {args.shotnumber} @{args.time}s, impurity $Z={args.Zimp}$")
    plt.subplots_adjust(hspace=0)
    plt.show()



if __name__ == "__main__":
    main()
