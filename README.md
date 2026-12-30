# hapke_tools
I wrote this set of MATLAB functions as part of my undergraduate thesis in order to model surface albedos for particulate mediums.  It allows you to invert spectra for single-scattering albedo, compute the Hapke Bidirectional Reflectance spectrum, and integrate over the viewing hemisphere to obtain the directional-hemispherical reflectance.

<img width="350.5" height="233" alt="brown_spectrum" src="https://github.com/user-attachments/assets/905abe38-10e4-4e5d-a3d5-d68bce0ed610" />

# Setup
Simply add ```hapke_tools``` to your MATLAB path or execute directly from within the script.

# Inversion for Single-Scattering Albedo
The ```invert``` function inverts a measured directional-hemispherical reflectance spectrum to obtain the single-scattering albedo ($\omega$) via the secant method. Before doing anything else:
1. Specify your convergence criterion of maximum absolute error between the inverted and measured spectra by the ```if max(abs(error)) < {value}``` line (19). The default is $1e-9$.
2. Configure the ```hem_hap``` function as described below.
Next, configure the inputs:
1. Import your measured spectrum as ```r_h```.
2. Specify ```max_iter``` as the maximum number of iterations for the inversion. Ensure that this value exceeds the number needed to fulfill your convergence criteria.
3. Specify the phase constants ```b``` and ```c``` to match ```hem_hap``` as explained in the below section.
4. Specify ```inc``` as the incidence angle of light from the measured spectrum.
5. Specify ```phi``` as the azimuth angle from the measured spectrum.
6. Specify ```S_0``` to match ```hem_hap``` as explained in the below section.
***NOTE:*** For inversion, the included parameters from the other functions must match those of the measured spectrum intended for inversion, not those of a desired resultant spectrum.

# Hemispherical Integration
The ```hem_hap``` function integrates the Hapke Bidirectional Reflectance computed with the inverted $\omega$ over the viewing hemisphere to obtain the hemispherical albedo. Before doing anything else:
1. Configure the ```hapke``` function as described below.
2. You can also adjust the resolution of the angular dimensions ```mu_e``` and ```phi_vec``` based on your compute availability. A higher resolution corresponds to more numerical integration points, and therefore a higher accuracy.
Next, configure the inputs:
1. Specify the phase constants ```b``` and ```c``` to match ```hapke``` as explained in the below section.
2. Specify ```inc``` as the incidence angle of light from the measured spectrum.
3. Specify ```phi``` as the azimuth angle from the measured spectrum.
4. Specify ```w``` as the single-scattering albedo obtained from ```invert```.
5. Specify ```S_0``` as described below.

# Hapke Modeling

The ```hapke``` function obtains the bidirectional reflectance spectrum of a particulate medium using Hapke's Model: https://agupubs.onlinelibrary.wiley.com/doi/10.1029/JB086iB04p03039. There are a few inputs that must be carefully configured:

1. The phase function $p$ is a two-term Legendre polynomial with phase coefficients ```b``` and ```c```. You may need to obtain these yourself from an optical database, but $b = 1.465$ and $c = 0.594$ work well as proxies for soil: https://www.sciencedirect.com/science/article/pii/003442579290072R.
2. Specify ```inc``` as the incidence angle of light for your simulated spectrum.
3. Specify ```e``` as the exitance angle of light (or detector incidence angle) for your simulated spectrum.
4. Specify ```psi``` as the azimuth angle for your simulated spectrum.
5. The filling factor ```phi``` is obtained by inversion of Hapke's Porosity Expression, where we use $h = 0.109$ from Soilspect as cited above:

   $$
   -\frac{\phi \ln\left(1 - 1.209\,\phi^{2/3}\right)}{1.209\,\phi^{2/3}} = \frac{8h}{3}
   $$

6. Specify ```w``` as the single-scattering albedo obtained from ```invert```.
7. The backscatter fraction ```S_0``` is obtained from the sample's real and imaginary indices of refraction $n$ and $k$ via:

   $$
   S(0) = \frac{(n-1)^2 + k}{(n+1)^2 + k}
   $$

   You can obtain ```n``` and ```k``` over your desired range from a variety of optical databases. I primarily used SSHADE and the EODG Aerosol Libraries:
   - https://www.sshade.eu/
   - https://eodg.atm.ox.ac.uk/ARIA/data?Minerals/Montmorillonite/Montmorillonite_(Querry_1987)/montmorillonite_Querry_1987.ri

# Citations
Please cite any use of an optical database as well as Hapke's 1981 work when using these subroutines.
