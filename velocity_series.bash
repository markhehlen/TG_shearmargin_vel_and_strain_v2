#!/bin/bash

## initialize conda to your conda installiation

# Conda initialization for Git Bash (generic)
# Works for any Windows user, regardless of username or install location

# Try standard install locations (Miniconda3 or Anaconda3)
for base in "$HOME/Miniconda3" "$HOME/miniconda3" "$HOME/Anaconda3" "$HOME/anaconda3"; do
    if [ -f "$base/etc/profile.d/conda.sh" ]; then
        . "$base/etc/profile.d/conda.sh"
        CONDA_FOUND=1
        break
    fi
done

# If not found in standard locations, try full path using 'where' (Windows tool)
if [ -z "$CONDA_FOUND" ]; then
    conda_exe="$(where conda 2>/dev/null | head -n 1 | tr -d '\r')"
    if [ -n "$conda_exe" ]; then
        base="$(dirname "$(dirname "$conda_exe")")"
        if [ -f "$base/etc/profile.d/conda.sh" ]; then
            . "$base/etc/profile.d/conda.sh"
            CONDA_FOUND=1
        fi
    fi
fi

# Final fallback
if [ -z "$CONDA_FOUND" ]; then
    echo "Error: Could not find conda initialization script."
    echo "Install Miniconda/Anaconda or add its path to this script."
    return 1
fi

# Quick check that the named envs exist (helpful early failure)
for env in gdal rioxarray_env basemap_plot; do
    if ! conda env list | grep -qE "^[[:space:]]*${env}[[:space:]]|\s${env}\s"; then
        echo "WARNING: conda environment '${env}' not found. 'conda run' will fail if env missing."
    fi
done


#prepare to crop the itslive annual mosaics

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
#list years
time=(2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024)

# crop out a file to just the amundsen sea sector for vx, vy, vx_err, vy_err
for t in "${time[@]}"; do

	gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc""":vx" itslive/vx_${t}.nc

	gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc""":vx_error" itslive/vx_err_${t}.nc
	
	gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc""":vy" itslive/vy_${t}.nc

	gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc""":vy_error" itslive/vy_err_${t}.nc
	
done

#and one for just v so we can rotate it and use it in utm13s basemaps
gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -co WRITE_GDAL_TAGS=YES -dstnodata -32767.0 "NETCDF:"""./itslive/ITS_LIVE_velocity_120m_RGI19A_2024_v02.1.nc""":v" itslive/v_2024.nc

#done with gdal for a second
conda deactivate

# Restore PATHing after finishing GDAL 
PATH="$OLD_PATH"
export GDAL_DATA="$OLD_GDAL_DATA"
export PROJ_DATA="$OLD_PROJ_DATA"

#prepare to rotate component velocity vectors from grid north to true north

conda activate rioxarray_env

# rotate component velocity vectors and errors
python ./scripts/rotate_vxvy_amundsen-RIOXARRAY.py
python ./scripts/rotate_vxvy_amundsen-RIOXARRAY-errors.py
# outputs look like ITS_LIVE_2024_vy_err_3031_rotated.nc

#done with xarray
conda deactivate

#back to gdal for an efficient reprojection
conda activate gdal

### THIS IS A CHECK TO MAKE SURE THAT IF YOU HAVAE GDAL ELSEWHERE ON YOUR SYSTEM PATH, THAT WE IGNORE IT
# Remove any path that contains 'gmt' (case-insensitive)
PATH=$(echo "$PATH" | tr ':' '\n' | grep -vi "gmt" | paste -sd ':' -)

# Prepend Conda env directories (GDAL binaries first)
if [ -n "$CONDA_PREFIX" ]; then
    export PATH="$CONDA_PREFIX/Library/bin:$CONDA_PREFIX/Scripts:$CONDA_PREFIX/bin:$PATH"
fi

export GDAL_DATA="$CONDA_PREFIX/Library/share/gdal"
export PROJ_DATA="$CONDA_PREFIX/Library/share/proj"

# Debug check
echo "Using GDAL from: $(which gdalwarp)"
gdalinfo --version

### END CHECK 

#reproject vx', vy', vx_err', vy_err' from polar sterographic to utm13s
gdalwarp \
  -overwrite \
  -s_srs EPSG:3031 \
  -t_srs "+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs" \
  -r bilinear \
  -of netCDF \
  -co WRITE_GDAL_TAGS=YES \
  -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vx_3031_rotated.nc \
  ./itslive/rotated_utm13s/vx_2024_utm.nc

gdalwarp \
  -overwrite \
  -s_srs EPSG:3031 \
  -t_srs "+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs" \
  -r bilinear \
  -of netCDF \
  -co WRITE_GDAL_TAGS=YES \
  -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vy_3031_rotated.nc \
  ./itslive/rotated_utm13s/vy_2024_utm.nc

gdalwarp \
  -overwrite \
  -s_srs EPSG:3031 \
  -t_srs "+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs" \
  -r bilinear \
  -of netCDF \
  -co WRITE_GDAL_TAGS=YES \
  -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vx_err_3031_rotated.nc \
  ./itslive/rotated_utm13s/vx_err_2024_utm.nc


gdalwarp \
  -overwrite \
  -s_srs EPSG:3031 \
  -t_srs "+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs" \
  -r bilinear \
  -of netCDF \
  -co WRITE_GDAL_TAGS=YES \
  -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vy_err_3031_rotated.nc \
  ./itslive/rotated_utm13s/vy_err_2024_utm.nc
  
 #and the 2024 v for later
gdalwarp \
  -overwrite \
  -s_srs EPSG:3031 \
  -t_srs "+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs" \
  -r bilinear \
  -of netCDF \
  -co WRITE_GDAL_TAGS=YES \
  -srcnodata -32767 -dstnodata -32767 \
  ./itslive/v_2024.nc \
  ./itslive/rotated_utm13s/v_2024_utm.nc 
  
# get the bed processed
gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:32713 -of netCDF -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""bed_data/BedMachineAntarctica-v3.nc""":bed" ./bed_data/bed_utm.nc

gdalwarp -overwrite -s_srs EPSG:3031 -t_srs EPSG:32713 -of GTiff -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline -dstnodata -32767.0 "NETCDF:"""bed_data/BedMachineAntarctica-v3.nc""":thickness" ./bed_data/thick_utm.nc

#clean up intermediate files
rm ./itslive/ITS_LIVE_2024_vx_3031_rotated.nc
rm ./itslive/ITS_LIVE_2024_vy_3031_rotated.nc
rm ./itslive/ITS_LIVE_2024_vx_err_3031_rotated.nc
rm ./itslive/ITS_LIVE_2024_vy_err_3031_rotated.nc

## done with gdal for now

conda deactivate

# Restore PATH after finishing GDAL 
PATH="$OLD_PATH"
export GDAL_DATA="$OLD_GDAL_DATA"
export PROJ_DATA="$OLD_PROJ_DATA"

## lets prep for the main velocity time series analysis across the four transects, T1, M1, M2, T2

conda activate rioxarray_env

python ./scripts/bed_transect_smoother.py
python ./scripts/proj_along_transect_hovmoller_dataout.py

