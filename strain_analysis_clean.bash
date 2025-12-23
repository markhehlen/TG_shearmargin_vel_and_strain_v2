#!/bin/bash

## initialize conda to your conda installiation

# Conda initialization for Git Bash (generic)
# Works for any Windows user, regardless of username or install location

CONDA_FOUND=""
for base in "$HOME/Miniconda3" "$HOME/miniconda3" "$HOME/Anaconda3" "$HOME/anaconda3"; do
    if [ -f "$base/etc/profile.d/conda.sh" ]; then
        . "$base/etc/profile.d/conda.sh"
        CONDA_FOUND=1
        break
    fi
done

if [ -z "$CONDA_FOUND" ]; then
    if command -v where >/dev/null 2>&1; then
        # windows/git-bash
        conda_exe="$(where conda 2>/dev/null | head -n 1 | tr -d '\r')"
    else
        # linux/mac
        conda_exe="$(which conda 2>/dev/null || true)"
    fi
    if [ -n "$conda_exe" ]; then
        base="$(dirname "$(dirname "$conda_exe")")"
        if [ -f "$base/etc/profile.d/conda.sh" ]; then
            . "$base/etc/profile.d/conda.sh"
            CONDA_FOUND=1
        fi
    fi
fi

if [ -z "$CONDA_FOUND" ]; then
    echo "Error: could not find conda init script. Install Miniconda/Anaconda or adjust script."
    return 1
fi

# Quick check that the named envs exist (helpful early failure)
for env in gdal rioxarray_env basemap_plot; do
    if ! conda env list | grep -qE "^[[:space:]]*${env}[[:space:]]|\s${env}\s"; then
        echo "WARNING: conda environment '${env}' not found. 'conda run' will fail if env missing."
    fi
done
# Base-station movement (optional)
# conda run -n rioxarray_env python ./scripts/calcuate_base_station_displacement.py

# Calculate velocities
conda run -n rioxarray_env python ./scripts/resurvey_get_velocities.py

# Node positions + initial strain outputs
conda run -n rioxarray_env python ./scripts/cronin_strain.py


######################################################################
# GDAL PART — gdal environment
######################################################################

echo "=== GDAL VERSION (from gdal env)==="
conda run -n gdal gdalinfo --version
echo ""

# Convert velocity NC → GeoTIFF
conda run -n gdal gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff \
    ./itslive/rotated_utm13s/vx_2024_utm.nc ./itslive/rotated_utm13s/vx_2024_utm.tiff

conda run -n gdal gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff \
    ./itslive/rotated_utm13s/vy_2024_utm.nc ./itslive/rotated_utm13s/vy_2024_utm.tiff

conda run -n gdal gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff \
    ./itslive/rotated_utm13s/vx_err_2024_utm.nc ./itslive/rotated_utm13s/vx_err_2024_utm.tiff

conda run -n gdal gdal_translate -a_srs EPSG:32713 -a_nodata 0.0 -of GTiff \
    ./itslive/rotated_utm13s/vy_err_2024_utm.nc ./itslive/rotated_utm13s/vy_err_2024_utm.tiff

# BedMachine bed
conda run -n gdal gdalwarp -overwrite \
    -s_srs EPSG:3031 -t_srs EPSG:32713 -of netCDF \
    -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP \
    -crop_to_cutline -dstnodata -32767.0 \
    "NETCDF:\"bed_data/BedMachineAntarctica-v3.nc\":bed" \
    ./bed_data/bed_utm.nc

# BedMachine thickness
conda run -n gdal gdalwarp -overwrite \
    -s_srs EPSG:3031 -t_srs EPSG:32713 -of GTiff \
    -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP \
    -crop_to_cutline -dstnodata -32767.0 \
    "NETCDF:\"bed_data/BedMachineAntarctica-v3.nc\":thickness" \
    ./bed_data/thick_utm.nc


######################################################################
# MATLAB PART — no conda activation
######################################################################

cd scripts/
matlab -batch "cronin_matlab_update_batch"
matlab -batch "cronin_matlab_nodes_batch"

# Optional supplement
# matlab -batch "alley_strain_rev"
# matlab -batch "allen_strain"
cd ..


######################################################################
# PLOTTING — basemap_plot env
######################################################################

conda run -n basemap_plot python ./scripts/quiverplots.py

echo "=== DONE ==="

 