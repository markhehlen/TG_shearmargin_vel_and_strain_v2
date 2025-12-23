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


########################
# 1) Crop ITS_LIVE mosaics to Amundsen sea sector (GDAL env)
########################
echo "=== Cropping ITS_LIVE annual mosaics (gdal env) ==="

years=(2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024)

for t in "${years[@]}"; do
    echo "  -> processing ${t}"

    # vx
    if [ ! -f "itslive/vx_${t}.nc" ]; then
        conda run -n gdal --no-capture-output gdalwarp -overwrite \
            -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF \
            -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
            -dstnodata -32767.0 \
            "NETCDF:./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc:vx" \
            "itslive/vx_${t}.nc"
    else
        echo "      vx_${t}.nc already exists, skipping."
    fi

    # vx_error
    if [ ! -f "itslive/vx_err_${t}.nc" ]; then
        conda run -n gdal --no-capture-output gdalwarp -overwrite \
            -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF \
            -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
            -dstnodata -32767.0 \
            "NETCDF:./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc:vx_error" \
            "itslive/vx_err_${t}.nc"
    else
        echo "      vx_err_${t}.nc already exists, skipping."
    fi

    # vy
    if [ ! -f "itslive/vy_${t}.nc" ]; then
        conda run -n gdal --no-capture-output gdalwarp -overwrite \
            -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF \
            -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
            -dstnodata -32767.0 \
            "NETCDF:./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc:vy" \
            "itslive/vy_${t}.nc"
    else
        echo "      vy_${t}.nc already exists, skipping."
    fi

    # vy_error
    if [ ! -f "itslive/vy_err_${t}.nc" ]; then
        conda run -n gdal --no-capture-output gdalwarp -overwrite \
            -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF \
            -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
            -dstnodata -32767.0 \
            "NETCDF:./itslive/ITS_LIVE_velocity_120m_RGI19A_${t}_v02.1.nc:vy_error" \
            "itslive/vy_err_${t}.nc"
    else
        echo "      vy_err_${t}.nc already exists, skipping."
    fi

done

# one v (magnitude) file for basemap
echo "=== crop v (magnitude) for basemap (2024) ==="
if [ ! -f "itslive/v_2024.nc" ]; then
	conda run -n gdal --no-capture-output gdalwarp -overwrite \
	  -s_srs EPSG:3031 -t_srs EPSG:3031 -of netCDF \
	  -cutline "./itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
	  -co WRITE_GDAL_TAGS=YES -dstnodata -32767.0 \
	  "NETCDF:./itslive/ITS_LIVE_velocity_120m_RGI19A_2024_v02.1.nc:v" \
	  "itslive/v_2024.nc"
else
	echo "      itslive/v_2024.nc already exists, skipping."
fi

########################
# 2) Rotate component vectors with rioxarray_env (safe)
########################
echo "=== Rotating vx/vy with rioxarray_env (python) ==="

conda run --live-stream -n rioxarray_env python ./scripts/rotate_vxvy_amundsen-RIOXARRAY.py
conda run --live-stream -n rioxarray_env python ./scripts/rotate_vxvy_amundsen-RIOXARRAY-errors.py
########################
# 3) Reproject rotated outputs to UTM13S (GDAL env)
########################
echo "=== Reproject rotated outputs to UTM zone 13S (gdal env) ==="

# helper proj string for UTM 13S
UTM13S='+proj=utm +zone=13 +south +datum=WGS84 +units=m +no_defs'

conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs "${UTM13S}" -r bilinear -of netCDF \
  -co WRITE_GDAL_TAGS=YES -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vx_3031_rotated.nc ./itslive/rotated_utm13s/vx_2024_utm.nc

conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs "${UTM13S}" -r bilinear -of netCDF \
  -co WRITE_GDAL_TAGS=YES -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vy_3031_rotated.nc ./itslive/rotated_utm13s/vy_2024_utm.nc

conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs "${UTM13S}" -r bilinear -of netCDF \
  -co WRITE_GDAL_TAGS=YES -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vx_err_3031_rotated.nc ./itslive/rotated_utm13s/vx_err_2024_utm.nc

conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs "${UTM13S}" -r bilinear -of netCDF \
  -co WRITE_GDAL_TAGS=YES -srcnodata -32767 -dstnodata -32767 \
  ./itslive/ITS_LIVE_2024_vy_err_3031_rotated.nc ./itslive/rotated_utm13s/vy_err_2024_utm.nc

# and rotate the v magnitude for basemap
conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs "${UTM13S}" -r bilinear -of netCDF \
  -co WRITE_GDAL_TAGS=YES -srcnodata -32767 -dstnodata -32767 \
  ./itslive/v_2024.nc ./itslive/rotated_utm13s/v_2024_utm.nc

########################
# 4) Process bed data (GDAL)
########################
echo "=== Process bed and thickness (gdal env) ==="
conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs EPSG:32713 -of netCDF \
  -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
  -dstnodata -32767.0 "NETCDF:./bed_data/BedMachineAntarctica-v3.nc:bed" ./bed_data/bed_utm.nc

conda run -n gdal --no-capture-output gdalwarp -overwrite \
  -s_srs EPSG:3031 -t_srs EPSG:32713 -of GTiff \
  -cutline "itslive/AdSeaSectorSHP.shp" -cl AdSeaSectorSHP -crop_to_cutline \
  -dstnodata -32767.0 "NETCDF:./bed_data/BedMachineAntarctica-v3.nc:thickness" ./bed_data/thick_utm.nc

########################
# 5) Clean up intermediate rotated files (optional)
########################
echo "=== Cleaning intermediate rotated files ==="
rm -f ./itslive/ITS_LIVE_2024_vx_3031_rotated.nc \
      ./itslive/ITS_LIVE_2024_vy_3031_rotated.nc \
      ./itslive/ITS_LIVE_2024_vx_err_3031_rotated.nc \
      ./itslive/ITS_LIVE_2024_vy_err_3031_rotated.nc

########################
# 6) Run the rest of the Python analyses
########################
echo "=== Bed transect & Hovmoller (rioxarray_env) ==="
conda run -n rioxarray_env --no-capture-output python ./scripts/bed_transect_smoother.py
conda run -n rioxarray_env --no-capture-output python ./scripts/proj_along_transect_hovmoller_dataout.py

echo "=== Cronin strain (rioxarray_env) ==="
conda run -n rioxarray_env --no-capture-output python ./scripts/cronin_strain.py

echo "=== Matlab steps (unchanged) ==="
# If you still want to call MATLAB from here, call it directly (no conda env).
# matlab -batch "cronin_matlab_update_batch"
# matlab -batch "cronin_matlab_nodes_batch"

echo "=== Quiver plotting (basemap_plot env) ==="
conda run -n basemap_plot --no-capture-output python ./scripts/quiverplots.py

echo "All done."
