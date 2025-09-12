import argparse

import AUG_data
import generate


def compare_DREAM_with_AUG_data(shotnumber, time):
    """
    Set up and run DREAM simulation with input data from experiment and compare bootstrap currents.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    """
    # bootstrap current from simulation
    do = generate.run_simulation(shotnumber, time)
    r_sim = do.grid.r
    jbs_sim = do.eqsys.j_bs.data

    # bootstrap current from experiment
    idf = AUG_data.IDF(shotnumber, time).load()
    r_exp = idf["radius"]
    jbs_exp = idf["bootstrap_current"]

    # comparison plot
    fig, ax = plt.subplots()
    ax.plot(r_sim, jbs_sim * 1e-3, label="DREAM")
    ax.plot(r_exp, jbs_exp * 1e-3, label="experiment")
    ax.set_ylabel(r"bootstrap current $j_{\rm bs}$ [kA]")
    ax.set_xlabel(r"minor radius $r$ [m]")


def compare_ion_densities(shotnumber, time):
    """

    """
    idf = AUG_data.IDF(shotnumber, time).load()
    r = idf["radius"]
    
    # ion density in simulation
    fD = (6 - profile_data["effective_charge"]) / 5
    fC = (profile_data["effective_charge"] - 1) / 30
    ni_sim = (fD + fC) * profile_data["electron_density"]

    # ion density from experiment
    ni_exp = profile_data["ion_density"]

    # comparison plot
    fig, ax = plt.subplots()
    ax.plot(r, ni_sim, label="DREAM")
    ax.plot(r, ni_exp, label="experiment")
    ax.set_ylabel(r"ion density $n_i$ [m$^{-3}$]")
    ax.set_xlabel(r"minor radius $r$ [m]")



def main():
    
    parser = argparse.ArgumentParser(description="Benchmark DREAM bootstrap implementation with AUG data")
    parser.add_argument(dest="shotnumber", type=int, help="AUG shot to load experimental data of")
    parser.add_argument(dest="time", type=float, help="Time at which to load input data")
    parser.add_argument("--ion_density", action="store_true", help="Compare ion densities used in simulation with experiment")
    args = parser.parse_args()

    compare_DREAM_with_AUG_data(args.shotnumber, args.time)

    if args.ion_density:
        compare_ion_densities(args.shotnumber, args.time)

    plt.show()



if __name__ == "__main__":
    main()
