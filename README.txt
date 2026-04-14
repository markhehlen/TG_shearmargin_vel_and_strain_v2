To reproduce the analysis for velocity and strain rate fields across the eastern shear margin of Thwaites, follow the steps below. it will generate the analyses in the velocity_analysis and strain_analysis folders respectively. Note that in this repository, the results are already there, these steps are purely for replication purposes, code validation, and if you wish, applying the workflow to other transects and gridded datsets elsewhere.

Note process vectorizing in py as well as batch setup used assistance from prompting from Google Gemini, and was reviewed and corrected line by line before deployment. Additional AI assistance was used in complex figure generation. 

------------------------------------------------------- 

Follow these steps to replicate the velocity timeseries and strain rate analyses

---you will need 1) a bash terminal, 2) conda, 3) matlab :( for step 4


-------------------------------------------------------

#1 prepare environments

#build conda environment for gdal with netcdf capability using provided gdal.yml
	
	conda create -f gdal.yml

#build conda environment for xarray using provided rioxarray.yml

	conda create -f rioxarray.yml
	
#build the basemap plotter

    conda create -f basemap_plot.yml

-------------------------------------------------------

#2 Download Data

#unfortunately this is manual at the moment, but we will preprocess the data before analysis to limit computational expense

	-download the its_live v2.1 annual velocity mosaics for 2014-2024	(88GB) 

		https://its-live-data.s3.amazonaws.com/index.html#velocity_mosaic/v2.1/annual/

		all files follow the pattern ITS_LIVE_velocity_120m_RGI19A_yyyy_V02.1.nc

		place these in the directory "itslive" with their default names

	-download the BedMachineAntarcticaV3.nc

		NSIDC is good, you will need a free EarthData login: https://nsidc.org/data/nsidc-0756/versions/3

		place this in the directory "bed_data"

-------------------------------------------------------

#3 Preprocess Data and run velocity timeseries analysis

# rather than fire off a bunch of python scripts developed over time, the workflow is set up by running "velocity_series.bash" from a base conda environment

	bash velocity_series.bash

## you should now have a series of figures and other outputs inside the "velocity_analysis" directory, referenced in the text

-------------------------------------------------------

#4 Preprocess field data and run strain analysis

# rather than fire off a bunch of python and matlab scripts, the workflow is set up by running "strain_analysis.bash"

	bash strain_analysis.bash

# you should now have a series of figures and csv/dataframes as well as various plots for comparing velocity and strain rate over the T2 seismic grid from GNSS and its_live
