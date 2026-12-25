0D Adiabatic Reactor

1. In MATLAB, set "ODAdiabaticReacter" as the current folder. The
   script requires Optimization Toolbox and the Cantera MATLAB
   toolbox with access to airNASA9ions.yaml.
2. Create Data and Data_HB&AR/AdiaReactor if needed, then run
   N2_5sp_CRM_Heatbath.m. The supplied setting is mode = [2 1].
3. The script saves the time histories in Data/N2CR_HB.mat and
   Data/N2CR_HB.dat. The detailed output is saved as the Data
   structure in Data_HB&AR/AdiaReactor/N2CR_HB.mat.

Input settings

Edit and save N2_5sp_CRM_Heatbath.m before running it.

- Near the top, set mode(1) = 2 for the 0D reactor. Set mode(2) = 1
  to include radiative losses or mode(2) = 0 to turn them off.
- In the mode(1) == 2 block, set t_min and t_max (s) for the first
  positive output time and the end time. Set n for the number of
  logarithmically spaced output times in that range.
- In the "initial condition" section under "De-excitation", edit
  Ttr(:), Tv_avg(1), and Te(1) for the initial translational-rotational,
  vibrational, and electron temperatures, respectively (K).
  The supplied values are 5250 K, 10500 K, and 10500 K.
- In the same section, P(1) is the reference pressure (Pa) used by
  Cantera to obtain the initial composition and density. The supplied
  case uses 1.2 MPa and composition = 'N2:1'. The reactor's initial
  pressure is then calculated from its densities and temperatures.
