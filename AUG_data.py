## download AUG experimental data (profiles from IDF, equilibrium from IDE)
import numpy as np
import scipy.interpolate as sc

import aug_sfutils as sf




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

        idf = sf.SFREAD(shotnumber, "IDF", exp="AUGD")
        if not idf.status:
            raise AssertionError(f"Could not find IDF data for shot {shotnumber}")
            
        # time index for profiles
        it = np.argmin(np.abs(idf.getobject("time") - time)) 

        # radial grid
        equ = sf.EQU(shotnumber, diag="IDE")
        _rho_pol = np.linspace(0, 1, 1_000)
        R, _ = sf.rhoTheta2rz(equ, _rho_pol, 0, t_in=time, coord_in="rho_pol")
        rho_pol = idf.getareabase("cde_rp")[:,it]
        self.r = sc.interp1d(_rho_pol, R[0,0,:] - R[0,0,0])(rho_pol) # DREAM coordinate system

        # bootstrap current profile
        self.bootstrap_current = idf.getobject("cde_bs")[it,:]
        
        # electron profiles
        self.electron_density = idf.getobject("cde_ne")[it,:]
        self.electron_temperature = idf.getobject("cde_te")[it,:]

        # ion profiles
        self.ion_density = idf.getobject("cde_ni")[it,:]
        self.ion_temperature = idf.getobject("cde_ti")[it,:]
        self.effective_charge = idf.getobject("cde_zeff")[it,:]


class IDE:

    def __init__(self, shotnumber, time):
        """
        Class for downloading IDE equilbrium.
        Based on 'getLUKE' function found in 'DREAM/tools/eqget/AUG.py'.
        
        int shotnumber: AUG shot to obtain data for.
        float time:     Timepoint of profiles in seconds.
        """
        



def main():
    
    idf = IDF(40655, 2.3)

    import matplotlib.pyplot as plt

    plt.plot(idf.r, idf.bootstrap_current)
    plt.show()



if __name__ == "__main__":
    main()



