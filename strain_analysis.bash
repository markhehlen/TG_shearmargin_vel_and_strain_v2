#!/bin/bash

# Conda initialization for Git Bash
if [ -f "/c/Users/markh/Miniconda3/etc/profile.d/conda.sh" ]; then
    . "/c/Users/markh/Miniconda3/etc/profile.d/conda.sh"
else
    echo "Conda initialization script not found!"
    exit 1
fi

conda activate rioxarray_env

## gotta get that base station movement
#python ./scripts/calcuate_base_station_displacement.py 

## calculate the velocities after correcting for the base station
python ./scripts/resurvey_get_velocities.py

# get the updated velocity and positions of nodes and intital outputs (python)
python ./scripts/cronin_strain.py


conda deactivate

#### now lets calcuate I-strain over the nodes as well as the satellite velocities via matlab (originally because the project was what is now supplement 1, comparing L-strain to I-strain, and between the two datasets, for which Karen Alley coded L-strain in matlab, and matlab chooses QII,QIV eigen vector directions differently than python.we fix this by converting cronin strain to MATLAB, and applying the eigen_flip function to align eigen vectors toward the flow direction). 

## matlab requires TIF files
conda activate gdal

### THIS IS A CHECK TO MAKE SURE THAT IF YOU HAVAE GDAL ELSEWHERE ON YOUR SYSTEM PATH, THAT WE IGNORE IT
#  for example, I have GMT on my (base), so I go ahead and kill the gmt pathing and restore after its done. 
# Save original PATH
OLD_PATH="$PATH"
OLD_GDAL_DATA="$GDAL_DATA"
OLD_PROJ_DATA="$PROJ_DATA"

# Remove any path that contains 'gmt' (case-insensitive)
PATH=$(echo "$PATH" | tr ':' '\n' | grep -vi "gmt" | paste -sd ':' -)

# Prepend Conda env directories (GDAL binaries first)
if [ -n "$CONDA_PREFIX" ]; then
    export PATH="$CONDA_PREFIX/Library/bin:$CONDA_PREFIX/Scripts:$CONDA_PREFIX/bin:$PATH"
fi

# Optional: force GDAL_DATA and PROJ_DATA from this environment
export GDAL_DATA="$CONDA_PREFIX/Library/share/gdal"
export PROJ_DATA="$CONDA_PREFIX/Library/share/proj"

# Debug check
echo "Using GDAL from: $(which gdalwarp)"
gdalinfo --version

### END CHECK 

## update the pointers in the matlab files and confirm the rotated file names
gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff ./itslive/rotated_utm13s/vx_2024_utm.nc ./itslive/rotated_utm13s/vx_2024_utm.tiff
gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff ./itslive/rotated_utm13s/vy_2024_utm.nc ./itslive/rotated_utm13s/vy_2024_utm.tiff
gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff ./itslive/rotated_utm13s/vx_err_2024_utm.nc ./itslive/rotated_utm13s/vx_err_2024_utm.tiff
gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff ./itslive/rotated_utm13s/vy_err_2024_utm.nc ./itslive/rotated_utm13s/vy_err_2024_utm.tiff


gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:32713 -of netCDF -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""bed_data/BedMachineAntarctica-v3.nc""":bed" ./bed_data/bed_utm.nc

gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:32713 -of GTiff -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""bed_data/BedMachineAntarctica-v3.nc""":thickness" ./bed_data/thick_utm.nc

conda deactivate

# Restore PATHing after finishing GDAL 
PATH="$OLD_PATH"
export GDAL_DATA="$OLD_GDAL_DATA"
export PROJ_DATA="$OLD_PROJ_DATA"

cd scripts/
matlab -batch "cronin_matlab_update_batch"
matlab -batch "cronin_matlab_nodes_batch"


## uncomment for supplement on logarithmic strain rates
#matlab -batch "alley_strain_rev.m"
#matlab -batch "allen_strain.m"

cd ..

## now lets get the quiver plots 
conda activate basemap_plot
python ./scripts/quiverplots.py

conda deactivate

 