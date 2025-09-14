# A minimal simulation for benchmarking bootstrap current.
import os
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.BootstrapCurrent as BootstrapCurrent
from DREAM import DREAMSettings, DREAMOutput, runiface

import AUG_data

NR = 100

def get_output_filename(shotnumber, time, Zimp, free, outdir="outputs"):
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    return f"{outdir}/output_{str(shotnumber)}_t={str(time)}s_Z={str(Zimp)}_free_{free}.h5"


def get_ion_densities(free, profile_data, Zimp):
    """
    Choose what experimental profile to disregard and calculate corresponding ion densities.
    Returns ion densities.

    str free:           Disregards one of 'Zeff', 'ne', 'ni'.
    dict profile_data:  Experimental profiles.
    int Zimp:           Charge number of impurity species.
    """
    match free:
        case "Zeff":
            ne = profile_data["electron_density"]
            ni = profile_data["ion_density"]
            nD = (Zimp * ni - ne) / (Zimp - 1)
            nZ = (ne - ni) / (Zimp - 1)

        case "ne":
            ni = profile_data["ion_density"]
            Zeff = profile_data["effective_charge"]
            nD = ni * Zimp * (Zimp - Zeff) / ((Zimp - 1) * (Zimp - Zeff + 1))
            nZ = ni * (Zeff - 1) / (Zimp**2 - Zeff * (Zimp - 1) - 1)
        

        case "ni":
            ne = profile_data["electron_density"]
            Zeff = profile_data["effective_charge"]
            nD = ne * (Zimp - Zeff) / (Zimp - 1)
            nZ = ne * (Zeff - 1) / (Zimp * (Zimp - 1))
    
    return nD, nZ

def run_simulation(shotnumber, time, Zimp, free="Zeff", verbose=True):
    """
    Sets up a simple DREAM simulation with bootstrap current included and runs it.
    Returns the corresponding DREAMOutput object.
    
    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    str free:       Don't fix one of 'Zeff', 'ne', 'ni'.
    """
    filename = get_output_filename(shotnumber, time, Zimp, free)
    if os.path.exists(filename):
        if verbose:
            print(f"Loading simulation stored at {filename}")
        return DREAMOutput(filename)


    # load AUG equilibrium
    ide = AUG_data.IDE(shotnumber, time)
    equilibrium_file = ide.load()

    # load AUG input profiles
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()
    r = profile_data["radius"]
    Te = profile_data["electron_temperature"]
    Ti = profile_data["ion_temperature"]

 
    # DREAM simulation setup
    ds = DREAMSettings()
    ds.other.include("fluid")

    # include bootstrap current
    ds.eqsys.j_bs.setMode(BootstrapCurrent.BOOTSTRAP_MODE_ENABLED)
    ds.eqsys.j_bs.setInitMode(BootstrapCurrent.BOOTSTRAP_INIT_MODE_OHMIC)   # this doesn't matter in this benchmark

    # set geometry
    ds.radialgrid.setNumerical(equilibrium_file)
    ds.radialgrid.setNr(NR)

    # set electron temperature
    ds.eqsys.T_cold.setPrescribedData(Te, radius=r)
    
    # set thermal ions (fully ionised D and C)
    nD, nZ = get_ion_densities(free, profile_data, Zimp)
    ds.eqsys.n_i.addIon(name="D", Z=1, isotope=2, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=nD, T=Ti, r=r)
    ds.eqsys.n_i.addIon(name="Z", Z=Zimp, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=nZ, T=Ti, r=r)

    # minimum setup for running simulation
    ds.eqsys.E_field.setPrescribedData(1)
    ds.radialgrid.setWallRadius(1.1*ds.radialgrid.a)
    ds.runawaygrid.setEnabled(False)
    ds.hottailgrid.setEnabled(False)

    # Set time stepper
    ds.timestep.setTmax(1e-6)
    ds.timestep.setNt(1)

    # run simulation
    if verbose:
        print(f"Running simulation and save output to {filename}")
    do = runiface(ds, quiet=True, outfile=filename)

    return do


