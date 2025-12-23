#!/usr/bin/env python
# coding: utf-8

# In[1]:


import netCDF4 as nc
import xarray as xr
import numpy as np
import rioxarray as rio


# In[13]:


## Open the data files for vx vy in EPSG 3031

# vxout=r'C:\Cambridge\Data\ITS_LIVE\historical\amundsen\vx_2023_rot3031.nc'
# vyout=r'C:\Cambridge\Data\ITS_LIVE\historical\amundsen\vy_2023_rot3031.nc'

vxout=r'./itslive/ITS_LIVE_2024_vx_err_3031_rotated.nc'
vyout=r'./itslive/ITS_LIVE_2024_vy_err_3031_rotated.nc'

# vxin=r'C:\Cambridge\Data\ITS_LIVE\historical\amundsen\vx_2023.nc'
# vyin=r'C:\Cambridge\Data\ITS_LIVE\historical\amundsen\vy_2023.nc'

vxin=r'./itslive/vx_err_2024.nc'
vyin=r'./itslive/vy_err_2024.nc'
# dsx= xr.open_dataset(alleypath_x,decode_coords="all")
# dsy= xr.open_dataset(alleypath_y,decode_coords="all")

dsx=rio.open_rasterio(vxin)
dsy=rio.open_rasterio(vyin)

fill=dsx.band.rio.nodata
# fill=dsx.attrs._FillValue


## Karen Has no Error Values
# open the data files for vx error, vy_error in EPSG 3031
# dsx_err=nc.Dataset('itslive_vxerr_amundsen.nc','r')
# dsy_err=nc.Dataset('itslive_vyerr_amundsen.nc','r')


# In[3]:


## Explicitly write in the CRS
dsx.rio.write_crs(3031, inplace=True).rio.set_spatial_dims(x_dim='x',y_dim='y', inplace=True).rio.write_coordinate_system(inplace=True)


# In[4]:


## Write it in for DY as well
dsy.rio.write_crs(3031, inplace=True).rio.set_spatial_dims(x_dim='x',y_dim='y', inplace=True).rio.write_coordinate_system(inplace=True)


# In[5]:


## vv this call values for the [time, x, y] array of values for our variable.
dsx.values[0,:,:]


# In[7]:


## set x, y length values from the shape -- just easy to call later
xlength = dsx['x'].shape[0]
ylength = dsx['y'].shape[0]


# In[8]:


## initalize new positional fields -- ie the numpy arrays that will hold the dot product projected values
## with the same fill value as the its_live mosaic 

## ie these are the placeholders so iterative loop adjustments dont fuck something up, we'll just replace our vx, vy values with these after the calculations

vx_prime = np.full_like(dsx.values,fill, dtype=np.double)
vy_prime = np.full_like(dsy.values, fill, dtype=np.double)


# In[9]:


print('x length equals', xlength)
print('y length equals', ylength)
print('fill equals', fill)


# In[10]:


## a check to make sure variables are loaded right
print("x =\n{}".format(dsx.x[:]))
print("y =\n{}".format(dsx.y[:]))


# In[12]:


#######
##  THIS METHOD CREATED AN ALL NEW (IE THIRD ARRAY SET) NETCDF, WHEREAS RIOXARRAY UPDATES THE LIVING ONE IN MEMORY, SO VX_PRIME/VY_PRIME SHOULD BE ENOUGH OF A PLACEHODLER FOR US
#######


# ### NOTE!!! if the file already exists, then trying to open to it freaks out over repeat variable names 

# ## create new netCDF for output vx, vy, set y,x dimensions
# ########nc_out=nc.Dataset('itslive_rot.nc','a',format='NETCDF4_CLASSIC')
# nc_out=nc.Dataset('itslive_rot_alley.nc','a',format='NETCDF4_CLASSIC')
# y_dim = nc_out.createDimension('y_utm',ylength)
# x_dim = nc_out.createDimension('x_utm',xlength)

# # for dim in nc_out.dimensions.items():
# #     print(dim)

# ## set title
# nc_out.title='Thwaites_Emargin_itslive_utm13S'

# ## now create the three variables
# x_utm = nc_out.createVariable('x_utm', np.float32, ('x_utm',))
# x_utm.units = 'm_east'
# x_utm.long_name = 'utm_13S_meters_easting'
# x_utm=x[:]
# y_utm = nc_out.createVariable('y_utm', np.float32, ('y_utm',))
# y_utm.units = 'm_north'
# y_utm.long_name = 'utm_13S_meters_northing'
# y_utm=y[:]

# # Define a 2D variable to hold the data
# vx_utm = nc_out.createVariable('vx_utm',np.float64,('y_utm','x_utm')) # note: unlimited dimension is leftmost
# vx_utm.units = 'm a-1' # meters per annum
# vx_utm.standard_name = 'x component velocity' # standard
# vx_utm.setncattr('grid_mapping','Polar_Stereographic')

# vx_err_utm = nc_out.createVariable('vx_err_utm',np.float64,('y_utm','x_utm')) # note: unlimited dimension is leftmost
# vx_err_utm.units = 'm a-1' # meters per annum
# vx_err_utm.standard_name = 'x component velocity error' # standard
# vx_err_utm.setncattr('grid_mapping','Polar_Stereographic')

# vy_utm = nc_out.createVariable('vy_utm',np.float64,('y_utm','x_utm')) # note: unlimited dimension is leftmost
# vy_utm.units = 'm a-1' # meters per annum
# vy_utm.standard_name = 'y component velocity' # standard
# vy_utm.setncattr('grid_mapping','Polar_Stereographic')

# vy_err_utm = nc_out.createVariable('vy_err_utm',np.float64,('y_utm','x_utm')) # note: unlimited dimension is leftmost
# vy_err_utm.units = 'm a-1' # meters per annum
# vy_err_utm.standard_name = 'y component velocity error' # standard
# vy_err_utm.setncattr('grid_mapping','Polar_Stereographic')

# ## this is supposed to set the CRS, but for some reason it does not, cannot read in gdal or QGIS
# crs=nc_out.createVariable('Polar_Stereographic', 'i4') ## 'c'
# #crs.spatial_ref = 'PROJCS["WGS 84 / Antarctic Polar Stereographic",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137.0,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",-71.0],PARAMETER["central_meridian",0],PARAMETER["scale_factor",1.0],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1]]'
# crs.spatial_ref ='PROJCS["WGS 84 / Antarctic Polar Stereographic", GEOGCS["WGS 84", DATUM["WGS_1984", SPHEROID["WGS 84",6378137,298.257223563, AUTHORITY["EPSG","7030"]], AUTHORITY["EPSG","6326"]], PRIMEM["Greenwich",0, AUTHORITY["EPSG","8901"]], UNIT["degree",0.0174532925199433, AUTHORITY["EPSG","9122"]], AUTHORITY["EPSG","4326"]], PROJECTION["Polar_Stereographic"], PARAMETER["latitude_of_origin",-71], PARAMETER["central_meridian",0], PARAMETER["false_easting",0], PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","3031"]]'

# #crs.spatial_ref='GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4326"]],PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",-71],PARAMETER["central_meridian",0],PARAMETER["scale_factor",1],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","3031"]]'
# #crs.spatial_ref='PROJCS["WGS 8'4 / Antarctic Polar Stereographic",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4326"]],PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",-71],PARAMETER["central_meridian",0],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",NORTH],AXIS["Northing",NORTH],AUTHORITY["EPSG","3031"]]'
# crs.grid_mapping_name = 'polar_stereographic'
# crs.straight_vertical_longitude_from_pole=0
# crs.latitude_of_projection_origin = -71
# crs.scale_factor_at_projection_origin=1
# crs.false_easting=0
# crs.false_northing=0
# # crs.semi_major_axis=6378.137
# # crs.semi_minor_axis=6356.752
# crs.semi_major_axis=6378137
# crs.semi_minor_axis=6356752
# crs.inverse_flattening=98.2572
# crs.GeoTransform='-2678407.5 120.0 0 2259847.5 0 -120.0'
# crs.spatial_proj4='+proj=stere +lat_0=-90 +lat_ts=-71 +lon_0=0 +k=1 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs'
# crs.spatial_epsg=3031


# ### FOR KAREN's SUBSET ONLY
# nc_out.setncattr('geospatial_bounds_crs', 'EPSG:3031')
# nc_out.setncattr('geospatial_x_min', float(-1499595.114))
# nc_out.setncattr('geospatial_x_max', float(-1367173.990))
# nc_out.setncattr('geospatial_y_min', float(-383594.115))
# nc_out.setncattr('geospatial_y_max', float(-302550.872))
# nc_out.setncattr('proj4', "+proj=stere +lat_0=-90 +lat_ts=-71 +lon_0=0 +datum=WGS84 +units=m +no_defs")


# nc_out


# ** lots of repeat units. it may be better to make these writes into functions and work them into the loop workflow?

# In[13]:


## quick check that we aren't dealing with any NAN or fill values
# for i in range(ylength):
#     for j in range(xlength):
#         if dsx.values[0,i,j]==fill:
#             print('fucked')


# In[14]:


## here we can start an iteration over the y,x shape of the netCDF
# for i in range(xlength):
#     for j in range(ylength):
#         ## make sure that we aren't wasting our time with fill values or NaNs
#             if dsx.values[0,j,i]!=fill:
#                 ## functions on this space


#                 ## define positional vector to point <<- prior work here was setting the position AS THE ROW/COL VALUE!?!?! LETS UPDATE THAT SHIT
#                 pos = [  dsx.y.values[j],  dsx.x.values[i]  ]
#                 pos_mag=np.sqrt(dsx.y.values[j]*dsx.y.values[j]+dsx.x.values[i]*dsx.x.values[i])
#                 ## define positional vector as unit vector to allow for projection of vx, vy onto it
#                 pos_unit = [    dsx.y.values[j]/pos_mag,     dsx.x.values[i]/pos_mag     ]
#                 ##define vy as a vector
#                 y_stereo = [   dsy.values[0,j,i],   0  ]
#                 ## define vx as a vector
#                 x_stereo = [0,dsx.values[0,j,i]]
#                 ## new value vy_utm = vy dot positional + vx dot positional
#                 vy_utm_temp = np.dot(y_stereo,pos_unit)+np.dot(x_stereo,pos_unit)
#                 ## store this value in a vy_prime raster matrix
#                 vy_prime[0,j,i]=vy_utm_temp
#                 ## define orthogonal positional vector: ortho_positional     instead of <y,x> choose <-x, y>
#                 ortho_pos = [-dsx.x.values[i],dsx.y.values[j]]
#                 ortho_pos_mag = np.sqrt(dsx.y.values[j]**2+dsx.x.values[i]**2)
#                 ortho_pos_unit= [-dsx.x.values[i]/ortho_pos_mag,   dsx.y.values[j]/ortho_pos_mag]
#                 ## new value vx_utm = vy dot ortho_positional + vx dot ortho_positional
#                 vx_utm_temp = np.dot(y_stereo, ortho_pos_unit) + np.dot(x_stereo,ortho_pos_unit)
#                 ## store this value in a vx_prime raster matrix
#                 vx_prime[0,j,i]=vx_utm_temp
                

                


# In[15]:


# ## Turns out that vectorizing this is like 100 times faster -- sick the LLM on the documentation

# # --- Define fill value ---
# fill = dsx.rio.nodata
# if fill is None:
#     fill = -32767

# # --- Build coordinate grids ---
# x = dsx.x.values
# y = dsx.y.values
# X, Y = np.meshgrid(x, y)

# # --- Compute position unit vectors ---
# pos_mag = np.sqrt(X**2 + Y**2)
# pos_mag = np.where(pos_mag == 0, np.nan, pos_mag)  # avoid div-by-zero

# pos_unit_x = X / pos_mag
# pos_unit_y = Y / pos_mag

# # Orthogonal (90° CCW)
# ortho_unit_x = -pos_unit_y
# ortho_unit_y = pos_unit_x

# # --- Velocity components ---
# vx = dsx.values[0, :, :]
# vy = dsy.values[0, :, :]

# # Mask invalids
# mask = (vx == fill) | np.isnan(vx) | np.isnan(vy)

# # --- Project velocities ---
# vy_prime = vx * pos_unit_x + vy * pos_unit_y
# vx_prime = vx * ortho_unit_x + vy * ortho_unit_y

# # Apply mask: set missing to fill value
# vy_prime[mask] = fill
# vx_prime[mask] = fill

# # --- Wrap into DataArrays ---
# def create_da(arr, name, description, units, fill_val, coords, dims):
#     da = xr.DataArray(
#         arr[np.newaxis, :, :],
#         coords=coords,
#         dims=dims,
#         name=name,
#         attrs={
#             "description": description,
#             "units": units
#         }
#     )
#     # Remove existing _FillValue if present
#     if "_FillValue" in da.attrs:
#         da.attrs.pop("_FillValue")
#     return da

# vy_da = create_da(
#     vy_prime, 
#     "vy_prime", 
#     "utm northing velocity component", 
#     dsx.attrs.get("units", "m/yr"), 
#     fill, 
#     dsx.coords, 
#     dsx.dims
# )

# vx_da = create_da(
#     vx_prime, 
#     "vx_prime", 
#     "utm easting velocity component", 
#     dsx.attrs.get("units", "m/yr"), 
#     fill, 
#     dsx.coords, 
#     dsx.dims
# )

# # Attach CRS if available
# try:
#     vx_da = vx_da.rio.write_crs(dsx.rio.crs)
#     vy_da = vy_da.rio.write_crs(dsx.rio.crs)
# except Exception:
#     pass

# # --- Export to NetCDF using fill value ---
# vx_da.to_netcdf(vxout, encoding={"vx_prime": {"_FillValue": fill, "zlib": True}})
# vy_da.to_netcdf(vyout, encoding={"vy_prime": {"_FillValue": fill, "zlib": True}})

# print(f"✅ Wrote reprojected NetCDFs:\n  {vxout}\n  {vyout}")


# In[14]:


## but it takes a few iterations to make the robot not error 

# import numpy as np
# import xarray as xr
import rioxarray

# -------------------------------
# INPUT / OUTPUT FILES
# -------------------------------
# vxin = "vx_input.tif"
# vyin = "vy_input.tif"
# vxout = "vx_prime.nc"
# vyout = "vy_prime.nc"

# -------------------------------
# OPEN RASTERS SAFELY
# -------------------------------
with rioxarray.open_rasterio(vxin, masked=True) as dsx, \
     rioxarray.open_rasterio(vyin, masked= True) as dsy:

     # --- Fill value ---
    try:
        fill = dsx.rio.nodata
        if fill is None:
            fill = -32767
    except AttributeError:
        # if .rio.nodata doesn't exist
        fill = 0

    # --- Coordinate grids ---
    x = dsx.x.values       # eastings
    y = dsx.y.values       # northings
    X, Y = np.meshgrid(x, y)

    # --- Radial unit vectors ---
    pos_mag = np.sqrt(X**2 + Y**2)
    pos_mag = np.where(pos_mag == 0, np.nan, pos_mag)  # avoid divide by zero

    pos_unit_x = X / pos_mag
    pos_unit_y = Y / pos_mag

    # --- Tangential unit vectors (clockwise) ---
    ortho_unit_x = pos_unit_y
    ortho_unit_y = -pos_unit_x

    # --- Load velocity components ---
         # check multi bands or masks

    vx=dsx.isel(band=0).values
    # print(vx)
    vy=dsy.isel(band=0).values

        
    # vx = dsx.values[0, :, :]  # shape (y, x)
    # vy = dsy.values[0, :, :]

    # --- Mask invalids ---
    mask = (vx == fill) | np.isnan(vx) | np.isnan(vy)

    # --- Project velocities ---
    vy_prime = vx * pos_unit_x + vy * pos_unit_y       # radial (outward from pole)
    vx_prime = vx * ortho_unit_x + vy * ortho_unit_y  # tangential (clockwise)

    # --- Apply mask: use fill value ---
    vx_prime[mask] = fill
    vy_prime[mask] = fill

    # --- Wrap into DataArrays ---
    def make_da(arr, name, description):
        da = xr.DataArray(
            arr[np.newaxis, :, :],
            coords=dsx.coords,
            dims=dsx.dims,
            name=name,
            attrs={
                "description": description,
                "units": dsx.attrs.get("units", "m/yr")
            }
        )
        # remove _FillValue from attrs if present
        da.attrs.pop("_FillValue", None)
        # attach CRS
        try:
            da = da.rio.write_crs(dsx.rio.crs)
        except Exception:
            pass
        return da

    vx_da = make_da(vx_prime, "vx", "Radial (Northing) velocity component")
    vy_da = make_da(vy_prime, "vy", "Tangential (Easting) velocity component")

    # --- Export to NetCDF with fill value ---
    vx_da.to_netcdf(vxout, encoding={"vx": {"_FillValue": fill, "zlib": True}})
    vy_da.to_netcdf(vyout, encoding={"vy": {"_FillValue": fill, "zlib": True}})

    print(f"✅ Reprojected NetCDFs written:\n  {vxout}\n  {vyout}")


# In[41]:


## close data
dsx.close()
dsy.close()
# dsx_err.close()
# dsy_err.close()


# In[15]:


## gdal translate from EPSG:3031 to UTM 13S
## fuck it just do it in the command line with gdal in a conda geospatial env
print(fill)


# In[ ]:




