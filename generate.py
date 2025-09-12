# A minimal simulation for benchmarking bootstrap current.
from DREAM.DREAMSettings import DREAMSettings
import DREAM.Settings.Solver as Solver
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.OhmicCurrent as OhmicCurrent
import DREAM.Settings.Equations.ElectricField as ElectricField
import DREAM.Settings.Equations.BootstrapCurrent as BootstrapCurrent
import DREAM.Settings.Equations.ColdElectronTemperature as Temperature

import AUG_data


NR = 100



def run_simulation(shotnumber, time):
    """
    Sets up a simple DREAM simulation with bootstrap current included and runs it.
    Returns the corresponding DREAMOutput object.

    int shotnumber: AUG shotnumber to load input data for.
    float time:     Timepoint in AUG shot to load input data.
    """
    # load AUG input profiles
    idf = AUG_data.IDF(shotnumber, time)
    profile_data = idf.load()

    # load AUG equilibrium
    ide = AUG_data.IDE(shotnumber, time)
    equilibrium_file = ide.load()


    # DREAM simulation setup
    ds = DREAMSettings()

    # include bootstrap current
    ds.eqsys.j_bs.setMode(BootstrapCurrent.BOOTSTRAP_MODE_ENABLED)
    ds.eqsys.j_bs.setInitMode(BootstrapCurrent.BOOTSTRAP_INIT_MODE_OHMIC)   # this doesn't matter in this benchmark

    # set geometry
    ds.radialgrid.setNumerical(equilibrium_file)
    ds.radialgrid.setNr(NR)

    # set electron temperature
    ds.eqsys.T_cold.setPrescribedData(profile_data["electron_temperature"], radius=profile_data["radius"])
    
    # set ions (D and C)
    fD = (6 - profile_data["effective_charge"]) / 5
    fC = (profile_data["effective_charge"] - 1) / 30
    ds.eqsys.n_i.addIon(
        name="D", Z=1, 
        iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, 
        n=fD * profile_data["electron_density"],
        T=profile_data["ion_temperature"],
        r=profile_data["radius"]
    )
    ds.eqsys.n_i.addIon(
        name="C", Z=6, 
        iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, 
        n=fC * profile_data["electron_density"],
        T=profile_data["ion_temperature"],
        r=profile_data["radius"]
    )

    # minimum setup for running simulation
    ds.radialgrid.setWallRadius(1.1*ds.radialgrid.a)
    ds.runawaygrid.setEnabled(False)
    ds.hottailgrid.setEnabled(False)
    ds.eqsys.E_field.setType(ElectricField.TYPE_SELFCONSISTENT)
    ds.eqsys.E_field.setInitialProfile(1)
    ds.eqsys.E_field.setBoundaryCondition(ElectricField.BC_TYPE_PRESCRIBED, V_loop_wall_R0=0, R0=ds.radialgrid.R0)
    ds.eqsys.j_ohm.setConductivityMode(OhmicCurrent.CONDUCTIVITY_MODE_SAUTER_COLLISIONAL) 
    ds.solver.setType(Solver.NONLINEAR)

    # Set time stepper
    ds.timestep.setTmax(1e-6)
    ds.timestep.setNt(1)

    # run simulation
    do = DREAM.runiface(ds)
    
    return do


