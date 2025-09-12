# A minimal simulation for benchmarking bootstrap current.
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.BootstrapCurrent as BootstrapCurrent
from DREAM import DREAMSettings, runiface

import AUG_data

NR = 100

def run_simulation(shotnumber, time, Zimp, fix_Zeff):
    """
    Sets up a simple DREAM simulation with bootstrap current included and runs it.
    The ion composition is approximated as mixture of fully ionised deuterium/carbon.
    Either fixes effective charge or ion density from experiment.
    Returns the corresponding DREAMOutput object.
    
    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    int Zimp:       Charge number of impurity species.
    bool fix_Zeff:  If True, fixes effective charge from experiment, otherwise fixes ion density.
    """
    # load AUG equilibrium
    ide = AUG_data.IDE(shotnumber, time)
    equilibrium_file = ide.load()

    # load AUG input profiles
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()
    r = profile_data["radius"]
    ne = profile_data["electron_density"]
    Te = profile_data["electron_temperature"]
    Ti = profile_data["ion_temperature"]

    # either fix effective charge or ion density
    if fix_Zeff:
        Zeff = profile_data["effective_charge"]
        nD = ne * (Zimp - Zeff) / (Zimp - 1)
        nZ = ne * (Zeff - 1) / (Zimp * (Zimp - 1))
    else:
        ni = profile_data["ion_density"]
        nD = (ne - ni) / (Zimp - 1)
        nZ = (Zimp * ni - ne) / (Zimp - 1)

    # DREAM simulation setup
    ds = DREAMSettings()

    # include bootstrap current
    ds.eqsys.j_bs.setMode(BootstrapCurrent.BOOTSTRAP_MODE_ENABLED)
    ds.eqsys.j_bs.setInitMode(BootstrapCurrent.BOOTSTRAP_INIT_MODE_OHMIC)   # this doesn't matter in this benchmark

    # set geometry
    ds.radialgrid.setNumerical(equilibrium_file)
    ds.radialgrid.setNr(NR)

    # set electron temperature
    ds.eqsys.T_cold.setPrescribedData(Te, radius=r)
    
    # set thermal ions (fully ionised D and C)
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
    do = runiface(ds, quiet=True, outfile="output.h5")

    return do


