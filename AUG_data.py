## download AUG experimental data (profiles from IDF, equilibrium from IDE)
import os
import sys
import numpy as np
import scipy.interpolate as sc

import DREAM

try:
    import aug_sfutils as sf
    TOK_ACCESS = True
    sys.path.append(os.path.join(os.path.dirname(DREAM.__file__), "../tools/eqget"))
    from AUG import getLUKE
except ModuleNotFoundError:
    TOK_ACCESS = False



class IDF:

    def __init__(self, shotnumber, time):
        """
        Class for downloading IDF profiles, being part of IDA framework using IDE equilibrium.
        Here we only consider profiles relevant for calculating the bootstrap current profile, as well as the bootstrap current itself.

        int shotnumber: AUG shot to obtain data for.
        float time:     Timepoint of profiles in seconds.
        """
        self.shotnumber = shotnumber
        self.time = time


    def load(self):
        """
        Load IDF profiles from either pre-downloaded loadfile or directly from AUG shotfile.
        """
        # load data if it already exists
        if os.path.exists(self.loadfile):
            profile_data = DREAM.DREAMIO.LoadHDF5AsDict(self.loadfile, lazy=False)
            return profile_data

        # downloading AUG data required access to AUG shotfiles
        if not TOK_ACCESS:
            raise ModuleNotFoundError("The Python library 'aug_sfutils' was not found. It is required to read shotfiles and download experimental data from AUG.")

        idf = sf.SFREAD(self.shotnumber, "IDF", exp="AUGD")
        if not idf.status:
            raise ValueError(f"Could not find IDF data for shot {shotnumber}")
            
        # time index for profiles
        it = np.argmin(np.abs(idf.getobject("time") - self.time)) 

        # radial grid
        equ = sf.EQU(shotnumber, diag="IDE")
        _rho_pol = np.linspace(0, 1, 1_000)
        R, _ = sf.rhoTheta2rz(equ, _rho_pol, 0, t_in=time, coord_in="rho_pol")
        rho_pol = idf.getareabase("cde_rp")[:,it]
        self.radius = sc.interp1d(_rho_pol, R[0,0,:] - R[0,0,0])(rho_pol) # DREAM coordinate system

        # bootstrap current profile
        self.bootstrap_current = idf.getobject("cde_bs")[it,:]
        
        # electron profiles
        self.electron_density = idf.getobject("cde_ne")[it,:]
        self.electron_temperature = idf.getobject("cde_te")[it,:]

        # ion profiles
        self.ion_density = idf.getobject("cde_ni")[it,:]
        self.ion_temperature = idf.getobject("cde_ti")[it,:]
        self.effective_charge = idf.getobject("cde_zeff")[it,:]

        # save to .h5 file
        profile_data = self.as_dict
        DREAM.DREAMIO.SaveDictAsHDF5(self.loadfile, profile_data)
        return profile_data

    @property
    def loadfile(self):
        return f"aug_data/profiles_{self.shotnumber}_t={self.time}s.h5"

    @property
    def as_dict(self):
        profile_data = {
            "radius":               self.raidus
            "bootstrap_current":    self.bootstrap_current,
            "electron_density":     self.electron_density,
            "electron_temperature": self.electron_temperature,
            "ion_density":          self.ion_density,
            "ion_temperature":      self.ion_temperature,
            "effective_charge":     self.effective_charge
        }
        return profile_data


class IDE:

    def __init__(self, shotnumber, time):
        """
        Class for downloading IDE equilbrium.
        Based on 'getLUKE' function found in 'DREAM/tools/eqget/AUG.py'.
        
        int shotnumber: AUG shot to obtain data for.
        float time:     Timepoint of profiles in seconds.
        """
        self.shotnumber = shotnumber
        self.time = time

    def load(self):
        """
        Load IDE equilibrium data from either pre-downloaded loadfile or directly from AUG shotfile.
        Returns name of equilibrium file used for setting up a DREAM numerical equilibrum.
        """
        if not os.path.exists(self.loadfile):
            if TOK_ACCESS:
                # from 'DREAM/tools/eqget/AUG.py'
                getLUKE(self.shotnumber, self.time, diag="IDE", filename=self.loadfile)
            else:
                raise ModuleNotFoundError("The Python library 'aug_sfutils' was not found. It is required to read shotfiles and download experimental data from AUG.")
            
        return self.loadfile

    @property
    def loadfile(self):
        return f"aug_data/equilibrium_{self.shotnumber}_t={self.time}s.h5"


