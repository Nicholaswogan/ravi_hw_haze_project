This repo is meant to be a sort updated version of the grid in `/Users/nicholas/Documents/Research_local/NPP/RaviHaze/calcs/photochem_grid.py`

Here, the update is that I'm using photochem v0.9.3: `reference/photochem-0.9.3`

In the new version of photochem there is a specifically supported coupled photochemistry-climate mode in reference/photochem-0.9.3/photochem/extensions/coupled.py. The nice thing about this mode is that it has state capture and restoration which is nice.

So, I want to make a new photochemical grid script. parallelization manamged by MPI. The two grid axes are the stellar type (we have f, g and k stars in input/ ), and the CH4/CO2 flux ratio