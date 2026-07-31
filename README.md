# Turbulence-based Planetary Boundary Layer Height (PBLH) Detection
<img align = "left" src="https://science.nasa.gov/wp-content/uploads/2023/11/sarp-patch.jpeg?w=1280&format=webp" alt="drawing" width="200"/> This project, initially developed during an internship at the [NASA Student Airborne Research Program (SARP)](https://science.nasa.gov/earth-science/early-career-opportunities/student-airborne-research-program/), explores a new way to quantify the planetary boundary layer (PBL). Typically meteorologists will use in situ measurements of temperature or relative humidity to identify the top of the PBL, but these can only be retrieved from radiosondes that are launched every few hours and provide limited spatial resolution. New remote sensing techniques have been developed to provide more widespread estimates of the PBL, such as airborne lidars and satellites. The de facto way to detect the PBLH from these instruments is via edge detection of aerosol layers, which readily reveals the boundary layer due to its well-known ability to trap aerosols. Meanwhile, the air inside the PBL is constantly mixed throughout the day due to convective heating from the surface. Despite this unique, well-defined property of the PBL, little research has been done on how to characterize the PBL using turbulence alone. This project provides a first step into extracting the PBLH using turbulence via edge detection on turbulence calculated from NASA's Aerosol Wind Profiler (AWP). I got to experience first-hand the collection of this data at SARP during our flight campaigns, which helped me to decide on pursuing this project idea.

## Layout

```
/code
  | - data_intake.py        Helper functions to extract data from the AWP and other instruments
  | - edge_detection.py     Algorithm to detect edges in the quantified turbulence
  | - turbulence.py         Algorithm to quantify turbulence
  | - turbulent_pblh.ipynb  ** MAIN NOTEBOOK ** Goes through the algorithm from data processing to analysis
  | - visualization.py      More helper functions to make plotting easier
/data
  |                         Location where data files should go
/figures
  |                         TBD
```

## Abstract
The planetary boundary layer height (PBLH) is a key control on various atmospheric processes impacting near-surface air quality and weather phenomena. An accurate characterization of the PBLH is essential for improving pollution forecasts and boundary-layer parameterizations in numerical weather and climate models. The PBLH is traditionally estimated using in situ measurements obtained from sondes, but in recent years new remote sensing applications such as airborne lidars have established themselves as powerful ways of retrieving the PBLH across space. NASA’s Aerosol Wind Profiler (AWP) is an airborne lidar that provides 3D wind structures which can be used to quantify turbulence in and above the boundary layer. However, a method of retrieving the PBLH from this new modality is yet to be established. This study investigates various edge-detection algorithms to estimate the PBLH from AWP curtains collected during the Westcoast & Heartland Hyperspectral Microwave Sensor Intensive Experiment (WHyMSIE) and the Student Airborne Research Program (SARP) campaigns. The algorithm searches for boundaries in Turbulence Kinetic Energy (TKE), a measure of variability in wind direction and speed, computed from the 3D wind curtains. The resultant PBLHs are compared to the mixing layer height products from the High Altitude Lidar Observatory (HALO) and the High Spectral Resolution Lidar 2 (HSRL-2). When validated against the mixing layer heights, the algorithm exhibits surface-dependent skill in PBLH identification, with estimates over land showing substantially better agreement than those over water. This algorithm provides a first step to detecting the PBLH in the spatial domain and opens the door for improved characterizations of the planetary boundary layer from turbulent properties.

## Acknowledgements
I would like to thank the SARP program managers for hosting the program, NASA's Kristopher Bedka for providing access to vertical wind data during WHyMSIE, Kate Lord and Angelique Demetillo for mentoring me during my research, and West Atmospheres 2026!
