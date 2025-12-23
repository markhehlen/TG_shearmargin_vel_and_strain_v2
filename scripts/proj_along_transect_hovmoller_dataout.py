#!/usr/bin/env python
# coding: utf-8

# In[1]:


## this code will take the TIME team transects across the shear margin
## project the itslive vx vy values to vlon vtran across these

## plot vlon over the transects as hovmoller 
## calculate dvlon/dy  - ID maximums
## calculate d2vlon/dy  - ID maximums

## export data per transect out for JMP plots 

import xarray as xr
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from shapely.geometry import LineString
from scipy.interpolate import RegularGridInterpolator
import glob
import datetime


# In[2]:


# --- Define the transect (s) ---
# Coordinates in the grid projection

## sites are T2, M2, M1, T1
y1_start, x1_start = -333335.5833, -1437166.411  # start point
y1_end, x1_end = -350493.232, -1426914.556      # end point
num_points1 = 20000/120                   # resolution along the transect

y2_start, x2_start = -314613.078, -1402555.548
y2_end, x2_end = -325233.37, -1391970.68
num_points2 = 15000/120

y3_start, x3_start = -280940.3, -1378192.6
y3_end, x3_end = -289466.031, -1365901.804
num_points3 = 15000/120

y4_start, x4_start = -242177.22, -1369430.55
y4_end, x4_end = -247625.27, -1350167.02
num_points4= 20000/120

transect_length=[20000, 15000, 15000, 20000]


# In[3]:


## make the transect point lists
xs1 = np.linspace(x1_start, x1_end, int(num_points1))
ys1 = np.linspace(y1_start, y1_end, int(num_points1))

xs2 = np.linspace(x2_start, x2_end, int(num_points2))
ys2 = np.linspace(y2_start, y2_end, int(num_points2))

xs3 = np.linspace(x3_start, x3_end, int(num_points3))
ys3 = np.linspace(y3_start, y3_end, int(num_points3))

xs4 = np.linspace(x4_start, x4_end, int(num_points4))
ys4 = np.linspace(y4_start, y4_end, int(num_points4))


# In[4]:


# --- Get sorted list of velocity files ---
vxfiles = sorted(glob.glob(r"./itslive/vx_????.nc"))  # only vx not vx_err
vyfiles = sorted(glob.glob(r"./itslive/vy_????.nc"))  # only vy not vy_err


# In[5]:


#### xs1 ys1 for example on transect values in, 
#### idx is len(vxfiles)
#### vxfiles and vyfiles are as they are
def get_vlon_vtran_on_transect(xs, ys, idx, vxfiles, vyfiles):

    ### define positional vector and orthogonal vector along transect
    x_start, x_end, y_start, y_end =min(xs), max(xs), min(ys), max(ys)
    xpos = x_start - x_end
    ypos = y_start - y_end
    
    pos_t=[ypos, xpos]
    pos_t_mag=np.sqrt(ypos**2+xpos**2)
    pos_t=pos_t/pos_t_mag
    
    ## orthogonal
    xpos_ortho = -xpos.item()
    ypos_ortho = ypos.item()
    
    ## flip the order
    pos_lon=[xpos_ortho, ypos_ortho]
    pos_lon_mag=np.sqrt(ypos_ortho**2+xpos_ortho**2)
    pos_lon=pos_lon/pos_lon_mag

    ## init some variables for temporary outputs of data on transects
    vx_hov=[]
    vy_hov=[]

    ## pull the data
    for i in range(idx):
        vx_ds=xr.open_dataset(vxfiles[i])
        vx_var=vx_ds["Band1"] #### --------------------------------------- depends on if gdal/xarray overrides var in batch script or not, may need to edit.
        vy_ds=xr.open_dataset(vyfiles[i])
        vy_var=vy_ds["Band1"]

        # scipy interpolaror
        interp_x=RegularGridInterpolator((vx_ds.y.values, vx_ds.x.values),vx_var.values)
        interp_y=RegularGridInterpolator((vy_ds.y.values, vy_ds.x.values),vy_var.values)

        transect_points= np.array(list(zip(ys, xs)))
        vx_on_transect=interp_x(transect_points)
        vy_on_transect=interp_y(transect_points)

        vx_hov.append(vx_on_transect)
        vy_hov.append(vy_on_transect)

    ## post loop, we will have a transect of data looking like vx_hov = [  [x0_yr1, .... xn_yr1], .... , [ x0_yrn, .... xn_yrn]  ] 
    
    ## project into vlon, vtran, assuming of course that the transects chosen were orthogonal to flow - at least for the data available at the time (2017?)
    ## intialize output variables
    vlon_hov=[]
    vtran_hov=[]
    
    ## first iterate over each year in vx_hov
    for i in range(len(vx_hov)):
        vlon_year=[]
        vtran_year=[]
        
        ## then over each transect value per year
        for j in range(len(vx_hov[0])):
    
            ## reproject
        
            vx= vx_hov[i][j]
            vy= vy_hov[i][j]

            ## velocity vector in raster space (y,x)
            v= np.array([vy, vx])



            ## projected components
            vlon=np.dot(v, pos_lon)
            vtran=np.dot(v,pos_t)

            #save transect spot in the year array
            vlon_year.append(vlon)
            vtran_year.append(vtran)

        ## append the year array to the full arrray
        vlon_hov.append(vlon_year)
        vtran_hov.append(vtran_year)
    # we can plot to make sure it looks good
    # plt.quiver(xs, ys, vx_hov[0], vy_hov[0], scale=100)
    # plt.quiver(xs, ys, [pos_t[1]]*len(xs), [pos_t[0]]*len(ys), color='r', label='Transect dir')
    # plt.quiver(xs, ys, [pos_lon[1]]*len(xs), [pos_lon[0]]*len(ys), color='g', label='Perp dir')
    # plt.legend()
    return vlon_hov, vtran_hov


# In[6]:

### go ahead and process transect velocities relative to the transect
t2_vlon, t2_vtran = get_vlon_vtran_on_transect(xs1, ys1, len(vxfiles), vxfiles, vyfiles)
m2_vlon, m2_vtran = get_vlon_vtran_on_transect(xs2, ys2, len(vxfiles), vxfiles, vyfiles)
m1_vlon, m1_vtran = get_vlon_vtran_on_transect(xs3, ys3, len(vxfiles), vxfiles, vyfiles)
t1_vlon, t1_vtran = get_vlon_vtran_on_transect(xs4, ys4, len(vxfiles), vxfiles, vyfiles)


# In[49]:


## filter data -by std dev
datalist=[t2_vtran, m2_vtran, m1_vtran, t1_vtran]
filtered_datalist = []

for idx, data in enumerate(datalist):
    data_arr = np.asarray(data)
    print(f"DEBUG: datalist[{idx}] shape = {data_arr.shape}")

for idx, data in enumerate(datalist):
    data_arr = np.array(data)  # shape (years, positions)
    filtered_data = np.empty_like(data_arr) * np.nan  # prepare array to hold filtered data
    
    for pos in range(data_arr.shape[1]):
        vals = data_arr[:, pos]
        mean = np.mean(vals)
        std = np.std(vals)
        
        # APPLY MASK FILTER FOR 2.5 SIMGA from mean
        mask = np.abs(vals - mean) <= 2.5 * std
        
        # assign filtered values, else nan
        filtered_data[:, pos] = np.where(mask, vals, np.nan)
    
    # Save filtered data in a dict with dynamic keys
    filtered_datalist.append(filtered_data)

    # Optional: print/save with dynamic name
    # print(f"filtered_fdata_{idx} ready with shape {filtered_data.shape}")

#stack each one
hov_data1 = np.array(filtered_datalist[0])  # shape: (time, distance)
hov_data2 = np.array(filtered_datalist[1])  # shape: (time, distance)
hov_data3 = np.array(filtered_datalist[2])  # shape: (time, distance)
hov_data4 = np.array(filtered_datalist[3])  # shape: (time, distance)

datalist=[hov_data1, hov_data2, hov_data3, hov_data4]


# In[50]:


### we don't actually call this one, but it was tested and not as good. 
## optional median based outlier filter 

def filter_outliers_mad(datalist, threshold=3.5, verbose=False):
    filtered_datalist = []

    for idx, data in enumerate(datalist):
        data_arr = np.array(data)
        filtered_data = np.empty_like(data_arr) * np.nan

        for pos in range(data_arr.shape[1]):
            vals = data_arr[:, pos]
            median = np.median(vals)
            mad = np.median(np.abs(vals - median))

            # Scaled MAD to approximate standard deviation
            modified_z_scores = 0.6745 * (vals - median) / (mad + 1e-8)

            mask = np.abs(modified_z_scores) < threshold

            if verbose:
                outliers = np.sum(~mask)
                print(f"Transect {idx+1} | Pos {pos:03}: MAD={mad:.2f}, outliers={outliers}")

            filtered_data[:, pos] = np.where(mask, vals, np.nan)

        filtered_datalist.append(filtered_data)

    return filtered_datalist


# In[51]:


# median_filtered_data=filter_outliers_mad(datalist)
# #stack each one
# hov_data1 = np.array(median_filtered_data[0])  # shape: (time, distance)
# hov_data2 = np.array(median_filtered_data[1])  # shape: (time, distance)
# hov_data3 = np.array(median_filtered_data[2])  # shape: (time, distance)
# hov_data4 = np.array(median_filtered_data[3])  # shape: (time, distance)

# datalist=[hov_data1, hov_data2, hov_data3, hov_data4]


# In[52]:


## hov plot stuff -- just some init for use later
# y-axis array
years=[2024, 2023, 2022, 2021, 2020, 2019, 2018, 2017, 2016, 2015, 2014]

# colorbar 
vmin = min(np.nanmin(hov_data1), np.nanmin(hov_data2), np.nanmin(hov_data3), np.nanmin(hov_data4))
vmax = max(np.nanmax(hov_data1), np.nanmax(hov_data2), np.nanmax(hov_data3), np.nanmax(hov_data4))

transect_name=['T2','M2','M1','T1']


# In[53]:


# plot all
transect_lengths = [20000, 15000, 15000, 20000]  # example lengths in meters
num_points = [num_points1, num_points2, num_points3, num_points4]


for i, (hov_data, length, npts) in enumerate(zip([hov_data1, hov_data2, hov_data3, hov_data4], transect_lengths, num_points), start=1):
    plt.figure(figsize=(4, 3), dpi=300)

    masked_data = np.ma.masked_invalid(hov_data)

    plt.imshow(masked_data, aspect='auto', cmap='YlGnBu_r',
               extent=[0, length / 1000, years[0], years[-1]],
               vmin=vmin, vmax=vmax)

    # plt.imshow(masked_data, aspect='auto', cmap='cividis',
    #            extent=[0, length / 1000, years[0], years[-1]],
    #            norm=LogNorm(vmin=max(vmin,0.001), vmax=vmax))
    
    plt.colorbar(label="velocity m a-1")
    plt.xlabel("Distance along transect (km)")
    plt.ylabel("Year")
    plt.title(f"Velocity record {transect_name[i-1]}")
    plt.savefig(f"./velocity_analysis/{transect_name[i-1]}_hovmoller.svg")
    #plt.show()


# In[54]:

## plot to check
# plt.quiver(xs4, ys4, vx_hov[0], vy_hov[0], scale=100)
# plt.quiver(xs4, ys4, [pos_t[1]]*len(xs4), [pos_t[0]]*len(ys4), color='r', label='Transect dir')
# plt.quiver(xs4, ys4, [pos_lon[1]]*len(xs4), [pos_lon[0]]*len(ys4), color='g', label='flow dir')
# plt.legend()


## This was odd to find. 
## weird, it is backwards, I guess we'll just map transverse then


# In[55]:

### lets get all the timeseries data and their deriviatives along transect for each year

def build_table(name, data, length, num_points):

    table=pd.DataFrame(columns=['transect_position','vlon', 'vlon14', 'dvlon14', 'dvlon14_abs', 'ddvlon14',  'vlon15', 'dvlon15', 'dvlon15_abs', 'ddvlon15',  'vlon16', 'dvlon16', 'dvlon16_abs', 'ddvlon16',  'vlon17', 'dvlon17', 'dvlon17_abs','ddvlon17',  'vlon18', 'dvlon18', 'dvlon18_abs', 'ddvlon18',  'vlon19', 'dvlon19', 'dvlon19_abs', 'ddvlon19',  'vlon20', 'dvlon20', 'dvlon20_abs', 'ddvlon20',  'vlon21', 'dvlon21', 'dvlon21_abs', 'ddvlon21', 'vlon22', 'dvlon22', 'dvlon22_abs', 'ddvlon22', 'vlon23', 'dvlon23','dvlon23_abs','ddvlon23', 'vlon24', 'dvlon24','dvlon24_abs','ddvlon24','vlon25','dvlon25','dvlon25_abs','ddvlon25'])
    table['transect_position']=np.linspace(0,length, int(num_points))

    for i in range(len(data)):

    ## iloc is [row, column]
        table.iloc[:,i*4+2]=data[i]

## save derivatives
    ## iterate over years
    for i in range(len(data)):
        ## iterate over posiiton
        for j in range(len(data[0])):
            if j!=0: # not first row
                table.iloc[j, i*4+3]=(data[i][j]-data[i][j-1])/(table.iloc[j,0]-table.iloc[j-1,0])
                table.iloc[j, i*4+4]=abs((data[i][j]-data[i][j-1])/(table.iloc[j,0]-table.iloc[j-1,0]))
            else:
                table.iloc[j, i*4+3]=0

        ## second derivatives
    for i in range(len(data)):
        ## iterate over posiiton
        for j in range(len(data[0])):
            if j!=0:
                table.iloc[j, i*4+5]=(table.iloc[j,i*4+3]-table.iloc[j-1,i*4+3])/(table.iloc[j,0]-table.iloc[j-1,0])
            else:
                table.iloc[j,i*4+5]=0
    ## we will have to manually stack all of them into a column called vel (total) to proccess in JMP
    
    ## save output by transect
    return table 


# In[56]:


tables = {}  # Create a dictionary to hold tables, its silly but it works

for i, name in enumerate(transect_name):
    tables[name] = build_table(
        name=name,
        data=filtered_datalist[i],
        length=transect_length[i],
        num_points=num_points[i]
    )

    ## access datatables with tables[T2]


# In[57]:


## export to disk
for name in transect_name:
    tables[name].to_csv(f'./velocity_analysis/{name}.csv')


# In[58]:


## Export size appropriate hov plots
transect_lengths = [20000, 15000, 15000, 20000]  # in meters
num_points = [num_points1, num_points2, num_points3, num_points4]
hov_data_list = [hov_data1, hov_data2, hov_data3, hov_data4]
for i, (hov_data, length, name) in enumerate(zip(filtered_datalist, transect_lengths, transect_name)):
    fig, ax = plt.subplots(figsize=(4, 3), dpi=300)
    
    im = ax.imshow(hov_data, aspect='auto', cmap='cividis',
                   extent=[0, length / 1000, years[0], years[-1]],
                   vmin=vmin, vmax=vmax)
    
    cbar = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.02)
    cbar.set_label("Velocity (m a⁻¹)")

    ax.set_xlabel("Distance along transect (km)")
    ax.set_ylabel("Year")
    ax.set_title(f"{name}")

    plt.tight_layout()
    plt.savefig(f"./velocity_analysis/{name}_hovmoller.svg", bbox_inches='tight')
    plt.close()


# In[59]:


## these plots were useful in the jupyternotebook for first passs visualization of the transect positon but aren't necessary for outputs 

## lets look at the dataframes by transect and see if we can get a numeric idea of the location of the shear margin

# tables['T2']

plt.figure(figsize=(10, 4))

# for year in range(14, 22):  # 2014–2022
for year in range(14,25):
    col = f"ddvlon{year}"
    if col in tables['M2'].columns:
        plt.plot(tables['M2']["transect_position"], tables['M2'][col], label=f"{2000+year}")

plt.xlabel("Position along transect (m)")
plt.ylabel("Longitudinal velocity (m a⁻¹)")
plt.title("ddVlon along transect M2 (2014–2024)")
plt.legend()
plt.grid(True)
plt.tight_layout()
#plt.show()


# In[60]:


plt.figure(figsize=(10, 4))

# for year in range(14, 22):  # 2014–2022
for year in range(14,25):
    col = f"dvlon{year}"
    if col in tables['M2'].columns:
        plt.plot(tables['M2']["transect_position"], tables['M2'][col], label=f"{2000+year}")

plt.xlabel("Position along transect (m)")
plt.ylabel("Longitudinal velocity (m a⁻¹)")
plt.title("dVlon along transect M2 (2014–2024)")
plt.legend()
plt.grid(True)
plt.tight_layout()
#plt.show()


# In[61]:


plt.figure(figsize=(10, 4))

# for year in range(14, 22):  # 2014–2022
for year in range(14,25):
    col = f"vlon{year}"
    if col in tables['M2'].columns:
        plt.plot(tables['M2']["transect_position"], tables['M2'][col], label=f"{2000+year}")

plt.xlabel("Position along transect (m)")
plt.ylabel("Longitudinal velocity (m a⁻¹)")
plt.title("Vlon along transect M2(2014–2024)")
plt.legend()
plt.grid(True)
plt.tight_layout()
#plt.show()


# In[62]:


## RUNNING AVERAGE OVER 4 PIXELS 
def add_running_avg_and_derivatives(tables, window=2, spacing=120):
    new_tables = {}

    for tname, df in tables.items():
        new_df = df.copy()
        pos = df["transect_position"].values

        for year in range(14, 22):  # 2016–2022
            vlon_col = f"vlon{year}"
            if vlon_col not in df.columns:
                continue

            vlon = df[vlon_col].values

            # Use convolution for running mean with edge-handling
            kernel = np.ones(window) / window
            vlon_ra = np.convolve(vlon, kernel, mode='same')
            
            # Save running average
            new_df[f"{vlon_col}_ra"] = vlon_ra

            # First derivative
            dvlon_ra = np.gradient(vlon_ra, spacing)
            new_df[f"d{vlon_col}_ra"] = dvlon_ra

            # Second derivative
            ddvlon_ra = np.gradient(dvlon_ra, spacing)
            new_df[f"dd{vlon_col}_ra"] = ddvlon_ra

        new_tables[tname] = new_df

    return new_tables


# In[63]:


tables_ra = add_running_avg_and_derivatives(tables, window=4, spacing=120)


# In[64]:


### pick some targets for shear margin position in regular data

from scipy.signal import argrelextrema


def find_high_vlon_features(tables, years=range(14, 25), vlon_thresh=(15,50), verbose=False):
    results = {}

    for tname, df in tables.items():
        features = []

### add abs() check ---------------------------------------------------------------
        for year in years:
            vlon_col = f"vlon{year}"
            dvlon_col = f"dvlon{year}"
            ddvlon_col = f"ddvlon{year}"

            if not all(col in df.columns for col in [vlon_col, dvlon_col, ddvlon_col]):
                continue  # Skip if data missing

            vlon = df[vlon_col].values
            dvlon = df[dvlon_col].values
            ddvlon = df[ddvlon_col].values
            pos = df["transect_position"].values

            # Local maxima for dvlon and ddvlon
            local_max_dvlon = argrelextrema(dvlon, np.greater, order=3)[0]
            local_max_ddvlon = argrelextrema(ddvlon, np.greater, order=3)[0]

            for idx in range(len(df)):
                if np.isnan(vlon[idx]) or np.isnan(dvlon[idx]) or np.isnan(ddvlon[idx]):
                    continue

                # if vlon[idx] > vlon_thresh:
                if vlon_thresh[0] < vlon[idx] < vlon_thresh[1]:
                    is_dvlon_peak = idx in local_max_dvlon
                    is_ddvlon_peak = idx in local_max_ddvlon

                    if is_dvlon_peak: #or is_ddvlon_peak:
                        features.append({
                            "transect": tname,
                            "year": 2000 + year,
                            "position": pos[idx],
                            "vlon": vlon[idx],
                            "dvlon": dvlon[idx],
                            "ddvlon": ddvlon[idx],
                            "dvlon_peak": is_dvlon_peak,
                            "ddvlon_peak": is_ddvlon_peak
                        })

                        if verbose:
                            print(f"{tname} | {2000 + year} | pos={pos[idx]:.1f} | "
                                  f"vlon={vlon[idx]:.2f}, dvlon={dvlon[idx]:.3f}, ddvlon={ddvlon[idx]:.4f} | "
                                  f"dvlon_peak={is_dvlon_peak}, ddvlon_peak={is_ddvlon_peak}")

        results[tname] = features

    return results


# In[65]:


tables


# In[66]:


###### THIS ONE IS GOOD FOR PICKIN SM START

def running_mean(x, y, window_meters):
    x = np.asarray(x)
    y = np.asarray(y)
    x_out, y_out = [], []
    for i in range(len(x)):
        mask = (x >= x[i] - window_meters/2) & (x <= x[i] + window_meters/2)
        if np.sum(mask) > 1:
            x_out.append(x[i])
            y_out.append(np.nanmean(y[mask]))
    return np.array(x_out), np.array(y_out)



def find_feature_points_strict_earliest(tables, years=range(14, 25), min_dvlon_threshold=0.015, vlon_frac_threshold=0.20):
    
    #Identify points per transect/year satisfying:
    #  (A) next dvlon local max after any dvlon local min > threshold
    #      AND vlon > fraction of final vlon
    #  (B) vlon > fraction of final vlon AND dvlon local max
    #Then pick earliest valid point (Condition A or B), ignoring indices in first 1/4 of transect. ~ because at some point, part of this is subjective
    #Returns dict[transect][year] = DataFrame of single matching point.
    
    results = {}

    for tname, df in tables.items():
        results[tname] = {}

        length = len(df)
        if tname=='T2':
            cutoff_idx = length // 4  # ignore first quarter  ~~~ you can change the ignore part if you want, but then you'll find margins beginning super early where vlon is tiny and changes are big
        elif tname=='M2':
            cutoff_idx = 16 ## 2000 meters
        elif tname=='M1':
            cutoff_idx = 16 ## 2000 meters
        elif tname=='T1':
            cutoff_idx = 16 ## 2000 meters
        for year in years:
            vlon_col = f"vlon{year}"
            dvlon_col = f"dvlon{year}"

            if not all(col in df.columns for col in [vlon_col, dvlon_col]):
                continue

            vlon = pd.to_numeric(df[vlon_col], errors="coerce").values
            ## absolute du/dy check
            dvlon = np.abs(pd.to_numeric(df[dvlon_col], errors="coerce").values)
            pos = pd.to_numeric(df["transect_position"], errors="coerce").values

            ## data are noisy, use 480m running mean
            RM_pos, RM_vlon = running_mean(pos, vlon, window_meters=480)
            RM_pos, RM_dvlon = running_mean(pos, dvlon, window_meters=480)
            if np.all(np.isnan(vlon)):
                continue

            final_vel = RM_vlon[~np.isnan(vlon)][-1]
            vlon_threshold = vlon_frac_threshold * final_vel

            ## search for local max/min by one entry, simplist definition
            local_max_idx = sorted(argrelextrema(RM_dvlon, np.greater, order=1)[0])
            local_min_idx = sorted(argrelextrema(RM_dvlon, np.less, order=1)[0])

            condA_candidates = []
            for min_i in local_min_idx:
                if min_i < cutoff_idx:
                    continue
                if dvlon[min_i] <= min_dvlon_threshold or np.isnan(RM_dvlon[min_i]):
                    continue
                next_max_candidates = [m for m in local_max_idx if m > min_i and m >= cutoff_idx]
                if not next_max_candidates:
                    continue
                next_max_i = next_max_candidates[0]
                if np.isnan(RM_vlon[next_max_i]):
                    continue
                if vlon[next_max_i] > vlon_threshold:
                    condA_candidates.append(next_max_i)

            condB_candidates = [idx for idx in local_max_idx if idx >= cutoff_idx and not np.isnan(RM_vlon[idx]) and not np.isnan(RM_dvlon[idx]) and RM_vlon[idx] > vlon_threshold]

            # Combine and pick earliest index
            all_candidates = [(idx, 'A') for idx in condA_candidates] + [(idx, 'B') for idx in condB_candidates]

            if not all_candidates:
                # no valid points found this year
                results[tname][2000 + year] = pd.DataFrame(columns=["transect","year","position","vlon","dvlon","conditionA","conditionB"])
                continue

            earliest_idx, cond = min(all_candidates, key=lambda x: x[0])

            results[tname][2000 + year] = pd.DataFrame([{
                "transect": tname,
                "year": 2000 + year,
                "position": pos[earliest_idx],
                "vlon": RM_vlon[earliest_idx],
                "dvlon": RM_dvlon[earliest_idx],
                "conditionA": cond == 'A',
                "conditionB": cond == 'B'
            }])

    return results

# find the starting points, strictly first (along transect from slow side) 
feature_points = find_feature_points_strict_earliest(tables, years=range(14, 25))

# Summarize with mean position and condition used
summary_rows = []
for tname, year_dict in feature_points.items():
    for year, df_year in year_dict.items():
        if df_year.empty:
            # No point found this year
            summary_rows.append({
                "Transect": tname,
                "Year": year,
                "MeanPosition": None,
                "ConditionUsed": "None"
            })
            continue

        mean_pos = df_year["position"].mean()
        cond_used = "A" if df_year["conditionA"].iloc[0] else "B"
        summary_rows.append({
            "Transect": tname,
            "Year": year,
            "MeanPosition": round(mean_pos, 2),
            "ConditionUsed": cond_used
        })
       # print(tname, mean_pos)
    # Overall mean for transect (all years combined)
    try:
        all_positions = pd.concat([df["position"] for df in year_dict.values() if not df.empty])
    except ValueError:
        continue  # skip this transect, no data at all
    all_conditions = [ "A" if df["conditionA"].iloc[0] else "B" for df in year_dict.values() if not df.empty]
    if not all_positions.empty:
        mean_all_pos = round(all_positions.mean(), 2)
        # If all conditions are same, show that, else show "Mixed"
        cond_set = set(all_conditions)
        cond_all = cond_set.pop() if len(cond_set) == 1 else "Mixed"

        summary_rows.append({
            "Transect": tname,
            "Year": "All",
            "MeanPosition": mean_all_pos,
            "ConditionUsed": cond_all
        })


summary_df = pd.DataFrame(summary_rows)
print(summary_df)


# In[92]:


## plot chosen transect start positions??

from scipy import stats

# Select your 4 transects (or adapt as needed)
transects = summary_df['Transect'].unique()[:4]

fig, axes = plt.subplots(1, 4, figsize=(16, 5), sharex=False, sharey=True)
axes = axes.flatten()

for i, tname in enumerate(transects):
    ax = axes[i]

    # --- Subset and clean ---
    df_plot = summary_df[(summary_df['Transect'] == tname) & (summary_df['Year'] != "All")].copy()
    df_plot = df_plot.dropna(subset=['MeanPosition'])
    df_plot['Year'] = pd.to_numeric(df_plot['Year'])

    # --- Data ---
    x = df_plot['Year'].values
    y = df_plot['MeanPosition'].values

    # --- Scatter points ---
    ax.scatter(x, y, color='blue')#, label='Data')

    # --- Linear regression ---
    slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
    y_fit = intercept + slope * x
    ax.plot(x, y_fit, color='red', linewidth=2)#, label='Best fit')

    # --- Annotate equation, R², and p-value ---
    eq_text = (
        f"y = {slope:.3f}x + {intercept:.2f}\n"
        f"R² = {r_value**2:.3f}\n"
        f"p = {p_value:.3e}"
    )
    ax.text(0.47, 0.98, eq_text, transform=ax.transAxes, fontsize=9,
            verticalalignment='top', bbox=dict(boxstyle='round,pad=0.3',
            facecolor='white', alpha=0.5))

    # --- Formatting ---
    ax.set_title(f"{tname}")
    ax.set_xlabel("Year")
    if i == 0:
        ax.set_ylabel("Annual Margin Initiaion Along Transect (m)")

    ax.grid(True)
    #ax.legend()

plt.tight_layout(rect=[0, .03, 1, 1])
fig.savefig("./velocity_analysis/shearmargin_mean_init_position_by_year.svg", format="svg")
#plt.show()



# In[68]:


### pick some targets for shear margin position in RUNNING AVERAGE data

from scipy.signal import argrelextrema

# def find_high_vlon_features(tables, years=range(14, 23), vlon_thresh=15, verbose=False):
def find_high_vlon_features_ra(tables, years=range(14, 25), vlon_thresh=(10, 40), verbose=False):
    results = {}

    for tname, df in tables.items():
        features = []

        for year in years:
            vlon_col = f"vlon{year}_ra"
            dvlon_col = f"dvlon{year}_ra"
            ddvlon_col = f"ddvlon{year}_ra"

            if not all(col in df.columns for col in [vlon_col, dvlon_col, ddvlon_col]):
                continue  # Skip if data missing

            vlon = df[vlon_col].values
            dvlon = df[dvlon_col].values
            ddvlon = df[ddvlon_col].values
            pos = df["transect_position"].values

            # Local maxima for dvlon and ddvlon
            local_max_dvlon = argrelextrema(dvlon, np.greater, order=3)[0]
            local_max_ddvlon = argrelextrema(ddvlon, np.greater, order=3)[0]

            for idx in range(len(df)):
                if np.isnan(vlon[idx]) or np.isnan(dvlon[idx]) or np.isnan(ddvlon[idx]):
                    continue

                # if vlon[idx] > vlon_thresh:
                if vlon_thresh[0] < vlon[idx] < vlon_thresh[1]:
                    is_dvlon_peak = idx in local_max_dvlon
                    is_ddvlon_peak = idx in local_max_ddvlon

                    if is_ddvlon_peak and (dvlon[idx]>= 0.01):
                        features.append({
                            "transect": tname,
                            "year": 2000 + year,
                            "position": pos[idx],
                            "vlon_ra": vlon[idx],
                            "dvlon_ra": dvlon[idx],
                            "ddvlon_ra": ddvlon[idx],
                            "dvlon_peak": is_dvlon_peak,
                            "ddvlon_peak": is_ddvlon_peak
                        })

                        if verbose:
                            print(f"{tname} | {2000 + year} | pos={pos[idx]:.1f} | "
                                  f"vlon={vlon[idx]:.2f}, dvlon={dvlon[idx]:.3f}, ddvlon={ddvlon[idx]:.3f} | "
                                  f"dvlon_peak={is_dvlon_peak}, ddvlon_peak={is_ddvlon_peak}")

        results[tname] = features

    return results

# In[69]:


### calc with results, not results_ra
# results_ra= find_high_vlon_features_ra(tables_ra, verbose=True)
results= find_high_vlon_features(tables, verbose=False)


# In[71]:


## go from a dictionary of lists of dictionaries,
## to a dictionary of dataframes, by Transect
results_df= {k: pd.DataFrame(v) for k, v in results.items()}


## sanity check: display some temp data
temp = results_df['T2'][results_df['T2'].year == 2022]
# print('ddvlon max, ', temp[temp['ddvlon']==max(temp['ddvlon'])])
# print('dvlon max, ', temp[temp['dvlon']==max(temp['dvlon'])])
# display(temp)


# In[72]:

## sanity check, look at the keys, make sure the strucuture is right
for key in results_df.keys():
    print(key)


# In[73]:


### picking the maximums from results_df

summary_dvlon= pd.DataFrame(columns=results_df['T2'].columns)
summary_ddvlon= pd.DataFrame(columns=results_df['T2'].columns)

## go over transects, years, get top dvlon, ddvlon (peak shear, and peak onset)
for t in list(results.keys()):
    for y in years:
        temp =results_df[t][results_df[t].year == y]
        top_ddvlon=temp[temp['ddvlon']==max(temp['ddvlon'])]
        top_dvlon= temp[temp['dvlon']==max(temp['dvlon'])]
        summary_ddvlon = pd.concat([summary_ddvlon, top_ddvlon], ignore_index=True)
        summary_dvlon = pd.concat([summary_dvlon, top_dvlon], ignore_index=True)

#summary_dvlon



## check where the bed concavity changes

import glob
import os
from scipy.interpolate import UnivariateSpline
f=glob.glob(r"./bed_data/*bed.txt")

t_len= [ 15000, 15000, 20000, 20000]

for i,file in enumerate(f):
    
    # Load Data
    beddata= pd.read_csv(f'{file}', names=['x','bed'], sep='\t')

    x = beddata.x
    y = beddata.bed
    
    spline = UnivariateSpline(x, y, s=1)

    # dense values for smooth fit
    x_dense = np.linspace(0, t_len[i], int(t_len[i]/120))
    y_dense = spline(x_dense)

    
    y_prime = spline.derivative(n=1)(x_dense)
    y_2prime =spline.derivative(n=2)(x_dense)

    filename=os.path.basename(file)
    name = filename[:2]
    
    # Plot
    fig, ax1 = plt.subplots(figsize=(10, 5))
    
    # Plot smoothed bed elevation (left y-axis)
    ax1.plot(x_dense, y_dense, 'b-', label='Smoothed Bed')
    ax1.set_xlabel('Distance along transect (m)')
    ax1.set_ylabel('Bed Elevation (m)', color='b')
    ax1.tick_params(axis='y', labelcolor='b')
    
    # Create right-side y-axis
    ax2 = ax1.twinx()
    ax2.plot(x_dense, y_2prime, 'r--', label='2nd Derivative')
    ax2.set_ylabel('2nd Derivative', color='r')
    ax2.tick_params(axis='y', labelcolor='r')
    
    # Title and layout
    plt.title(f'Bed at {name}')
    fig.tight_layout()  # Adjusts layout to prevent label overlap
    plt.grid()
    #plt.show()
   
    xy=np.column_stack((x_dense, y_dense, y_prime, y_2prime))
    # print(name)
    # print(xy)
    np.savetxt(f'./velocity_analysis/{filename[:5]}_smooth.csv',xy, delimiter=',')
    
    # Find indices where second derivative changes sign
    sign_changes = np.where(np.diff(np.sign(y_2prime)))[0]
    
    # Estimate crossing x axis by linear interpolation between points around sign change
    zero_crossings = []
    for idx in sign_changes:
        x0, x1 = x_dense[idx], x_dense[idx+1]
        y0, y1 = y_2prime[idx], y_2prime[idx+1]
        
        # Linear interpolation for x crossing: x_zero = x0 - y0 * (x1 - x0) / (y1 - y0)
        x_zero = x0 - y0 * (x1 - x0) / (y1 - y0)
        zero_crossings.append(x_zero)
    
#    print(f'{name} Second derivative x crossings at x =')
#    print(zero_crossings)


# In[77]:


## lets get bed topography convacity changes for comparison with peak strain rates (dvlon/dy)

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import UnivariateSpline
import glob
import os

f = glob.glob(r"./bed_data/*bed.txt")
t_len = [15000, 15000, 20000, 20000]

# Dictionary to hold concavity change locations per transect
concavity_dict = {}

for i, file in enumerate(f):
    beddata = pd.read_csv(f'{file}', names=['x', 'bed'], sep='\t')
    x = beddata.x
    y = beddata.bed

    spline = UnivariateSpline(x, y, s=1)
    x_dense = np.linspace(0, t_len[i], int(t_len[i] / 120))
    y_dense = spline(x_dense)
    y_2prime = spline.derivative(n=2)(x_dense)

    filename = os.path.basename(file)
    name = filename[:2].capitalize()

    # Find zero crossings of the second derivative
    sign_changes = np.where(np.diff(np.sign(y_2prime)))[0]
    zero_crossings = []
    for idx in sign_changes:
        x0, x1 = x_dense[idx], x_dense[idx + 1]
        y0, y1 = y_2prime[idx], y_2prime[idx + 1]
        x_zero = x0 - y0 * (x1 - x0) / (y1 - y0)
        zero_crossings.append(x_zero)

    # Save zero crossings in the dictionary under the transect name
    concavity_dict[name] = zero_crossings

# Create DataFrame from dictionary
concavity_changes = pd.DataFrame.from_dict(concavity_dict, orient='index').transpose()

# Optional: Save to CSV
concavity_changes.to_csv("./velocity_analysis/concavity_changes.csv", index=False)


# In[96]:

## check 
results_df['T2'][results_df['T2']['year']==2024]


# In[81]:


### lets grab the nearest bed concavity change, and plot correlation and RMSE
# save that as used_positions_per_transect

from sklearn.metrics import r2_score, mean_squared_error
import numpy as np

from sklearn.metrics import r2_score, mean_squared_error
import numpy as np

def find_nearest(array, value):
    array = np.asarray(array.dropna())
    if len(array) == 0:
        return np.nan, -1
    idx = (np.abs(array - value)).argmin()
    return array[idx], idx

r2_results = {}
used_positions_per_transect = {} 

for name in transect_name:
    name_cap = name.capitalize()

    if name_cap not in results_df:
        print(f"No results data for {name_cap}")
        continue

    concavity_col = concavity_changes.get(name_cap)
    if concavity_col is None:
        print(f"No concavity data for {name_cap}")
        continue

    r2_results[name_cap] = {}
    used_positions_per_transect[name_cap] = {}

    for year in results_df[name_cap]['year'].unique():
        df_year = results_df[name_cap][results_df[name_cap]['year'] == year]
        peak_positions = df_year.loc[df_year['dvlon_peak'], 'position'].values

        if len(peak_positions) == 0:
            continue

        selected_values = []
        selected_indices = []

        valid_concavity_series = concavity_col.dropna()
        concavity_values = valid_concavity_series.values
        concavity_index_map = valid_concavity_series.index

        for pos in peak_positions:
            val, idx = find_nearest(pd.Series(concavity_values), pos)
            selected_values.append(val)
            if idx != -1:
                selected_indices.append(concavity_index_map[idx])

        selected_values = np.array(selected_values)
        selected_indices_set = set(selected_indices)

        valid = ~np.isnan(selected_values)
        if np.sum(valid) < 2:
            continue

        valid_peak_positions = peak_positions[valid]
        valid_selected = selected_values[valid]

        r2 = r2_score(valid_peak_positions, valid_selected)
        rmse = np.sqrt(mean_squared_error(valid_peak_positions, valid_selected))

        r2_results[name_cap][year] = r2

        all_valid_indices = set(valid_concavity_series.index)
        unused_indices = all_valid_indices - selected_indices_set
        total_valid = len(all_valid_indices)
        unused_count = len(unused_indices)

        # Store used concavity positions per transect/year
        used_positions_per_transect[name_cap][year] = np.round(valid_selected, 1).tolist()

        print(f"\n{name_cap} | Year: {year}")
        print(f"  R²:   {r2:.3f}")
        print(f"  RMSE: {rmse:.2f} meters  ({round(rmse/120,2)} pixels ITSLIVE, {round(rmse/500,2)} pixels BEDMACHINE)")
        print(f"  Used concavity switch values: {used_positions_per_transect[name_cap][year]}")
        print(f"  Unused: {unused_count} out of {total_valid} valid concavity switches")

        ## robot update to help output as csv
        import csv
        import os

        csv_file = "./velocity_analysis/used_positions_for_convcavity-peak-dudy_rmse.csv"
        write_header = not os.path.exists(csv_file)

        with open(csv_file, "a", newline="") as f:
            writer = csv.writer(f)

            # Write header once
            if write_header:
                writer.writerow([
                    "Transect",
                    "Year",
                    "R2",
                    "RMSE_m",
                    "RMSE_px_ITSLIVE",
                    "RMSE_px_BEDMACHINE",
                    "Used_positions",
                    "Unused_count",
                    "Total_valid"
                ])

            writer.writerow([
                name_cap,
                year,
                round(r2, 3),
                round(rmse, 2),
                round(rmse/120, 2),
                round(rmse/500, 2),
                ";".join(map(str, used_positions_per_transect[name_cap][year])),  # or JSON
                unused_count,
                total_valid,
            ])


# Now you have:
# used_positions_per_transect = { transect_name: { year: [used positions] } }


# In[82]:
### make a LaTeX table output for the paper
"""
## .tex workable table output
# Collect rows
rows = []
for transect, year_dict in r2_results.items():
    for year, r2 in year_dict.items():
        df_year = results_df[transect][results_df[transect]['year'] == year]
        peak_positions = df_year.loc[df_year['dvlon_peak'], 'position'].values
        
        concavity_col = concavity_changes[transect].dropna()
        concavity_values = concavity_col.values
        
        valid_peak_positions = []
        valid_selected = []
        for pos in peak_positions:
            val, _ = find_nearest(pd.Series(concavity_values), pos)
            if not np.isnan(val):
                valid_peak_positions.append(pos)
                valid_selected.append(val)
        
        if len(valid_selected) < 2:
            continue
        
        rmse = np.sqrt(mean_squared_error(valid_peak_positions, valid_selected))
        
        rows.append({
            "Transect": transect,
            "Year": year,
            "R2": f"{r2:.3f}",
            "RMSE": f"{rmse:.1f}"
        })

# Create DataFrame
results_table = pd.DataFrame(rows)

# Save CSV
results_table.to_csv("transect_r2_rmse.csv", index=False)

# Create LaTeX table
latex_table = results_table.to_latex(
    index=False,
    column_format="lccc",
    caption="Correlation ($R^2$) and RMSE between peak positions and nearest concavity change for each transect/year.",
    label="tab:transect_r2_rmse"
)

# Save LaTeX table to file
with open("transect_r2_rmse.tex", "w") as f:
    f.write(latex_table)

print(latex_table)
"""

# In[83]:
## make a BETTER LaTeX table for paper 

"""
from scipy.stats import pearsonr
import pandas as pd
import numpy as np
from sklearn.metrics import mean_squared_error

rows = []
for transect, year_dict in r2_results.items():
    first = True  # flag to only print transect name once
    for year, r2 in sorted(year_dict.items()):
        df_year = results_df[transect][results_df[transect]['year'] == year]
        peak_positions = df_year.loc[df_year['dvlon_peak'], 'position'].values

        concavity_col = concavity_changes[transect].dropna()
        concavity_values = concavity_col.values

        valid_peak_positions = []
        valid_selected = []
        for pos in peak_positions:
            val, _ = find_nearest(pd.Series(concavity_values), pos)
            if not np.isnan(val):
                valid_peak_positions.append(pos)
                valid_selected.append(val)

        if len(valid_selected) < 2:
            continue

        rmse = np.sqrt(mean_squared_error(valid_peak_positions, valid_selected))

        # Pearson correlation test
        r, pval = pearsonr(valid_peak_positions, valid_selected)
        r2_from_r = r**2

        rows.append({
            "Transect": transect if first else "",  # only first row gets name
            "Year": year,
            "R2": f"{r2_from_r:.3f}",
            "RMSE": f"{rmse:.1f}",
            "pval": pval
        })
        first = False

results_table = pd.DataFrame(rows)

# Build LaTeX table manually to control bolding
latex_lines = []
latex_lines.append("\\begin{table}")
latex_lines.append("\\centering")
latex_lines.append("\\caption{Correlation ($R^2$) and RMSE between peak positions and nearest concavity change for each transect/year. Significant correlations ($p<0.05$) are in bold.}")
latex_lines.append("\\label{tab:transect_r2_rmse}")
latex_lines.append("\\begin{tabular}{lccc}")
latex_lines.append("\\toprule")
latex_lines.append("Transect & Year & $R^2$ & RMSE (m) \\\\")
latex_lines.append("\\midrule")

for _, row in results_table.iterrows():
    tran = row["Transect"]
    year = row["Year"]
    r2 = row["R2"]
    rmse = row["RMSE"]

    if (row["pval"] < 0.05) & (float(row['RMSE'])<500):
        tran = f"\\textbf{{{tran}}}" if tran != "" else tran
        year = f"\\textbf{{{year}}}"
        r2 = f"\\textbf{{{r2}}}"
        rmse = f"\\textbf{{{rmse}}}"

    line = f"{tran} & {year} & {r2} & {rmse} \\\\"
    latex_lines.append(line)

latex_lines.append("\\bottomrule")
latex_lines.append("\\end{tabular}")
latex_lines.append("\\end{table}")

latex_table_bold = "\n".join(latex_lines)

with open("transect_r2_rmse_bold.tex", "w") as f:
    f.write(latex_table_bold)

print(latex_table_bold)
"""



# In[84]:


## list the reoccuring positions by transect
from collections import defaultdict

# We want to find recurring concavity positions per transect
recurring_positions_per_transect = {}

for transect, year_dict in used_positions_per_transect.items():
    # Flatten all used positions for all years into one list
    all_positions = []
    for positions in year_dict.values():
        all_positions.extend(positions)
    # Round to avoid floating point tiny differences, e.g. 0.1m precision
    all_positions_rounded = [round(pos, 1) for pos in all_positions]
    
    # Count appearances per position
    from collections import Counter
    counts = Counter(all_positions_rounded)
    
    # Recurring means count > 1
    recurring_positions = sorted([pos for pos, c in counts.items() if c > 1])
    recurring_positions_per_transect[transect] = recurring_positions

# Print results
for transect, rec_positions in recurring_positions_per_transect.items():
    print(f"{transect}:")
    print(f"  Recurring positions over years ({len(rec_positions)} total):")
    print(f"  {rec_positions}")
    print()

#robot csv update output
import csv
import os

csv_file = "./velocity_analysis/recurring_bed_concavity_positions.csv"
write_header = not os.path.exists(csv_file)

with open(csv_file, "a", newline="") as f:
    writer = csv.writer(f)

    # Write header once
    if write_header:
        writer.writerow([
            "Transect",
            "Num_recurring_positions",
            "Recurring_positions"
        ])

    for transect, rec_positions in recurring_positions_per_transect.items():
        writer.writerow([
            transect,
            len(rec_positions),
            ";".join(map(str, rec_positions))  # or JSON if preferred
        ])

# In[85]:


bed_files = {
    'T2': './bed_data/t2bed_smooth.csv',
    'M2': './bed_data/m2bed_smooth.csv',
    'M1': './bed_data/m1bed_smooth.csv',
    'T1': './bed_data/t1bed_smooth.csv'
}

bed_df = {}

for transect, filename in bed_files.items():
    # Load data assuming tab-separated and two columns: position and bed
    df = pd.read_csv(filename, sep=',', names=['position', 'bed', 'dbed', 'ddbed'])

    bed_df[transect] = df

# In[87]:


def running_mean(x, y, window_meters):
    x = np.asarray(x)
    y = np.asarray(y)
    x_out, y_out = [], []
    for i in range(len(x)):
        mask = (x >= x[i] - window_meters/2) & (x <= x[i] + window_meters/2)
        if np.sum(mask) > 1:
            x_out.append(x[i])
            y_out.append(np.nanmean(y[mask]))
    return np.array(x_out), np.array(y_out)


## this plot function was completely built off long prompt via OpenAI
def extract_years(df):
    return sorted(set(int(col[-2:]) + 2000 for col in df.columns if col.startswith('vlon') and col != 'vlon'))

fig, axes = plt.subplots(1, 4, figsize=(22, 5), sharey=True)

for i, transect in enumerate(['T2','M2','M1','T1']):
    ax = axes[i]
    df = tables[transect]
    positions = df['transect_position'].values
    years = extract_years(df)

    vlon_matrix = []

    # Plot each year's smoothed vlon
    for year in years:
        col = f'vlon{str(year)[-2:]}'
        if col in df:
            y = pd.to_numeric(df[col], errors='coerce').values
            x_smooth, y_smooth = running_mean(positions, y, window_meters=480)
            ax.plot(x_smooth, y_smooth, label=str(year), alpha=0.4)
            vlon_matrix.append(y)

    # Stack to array for mean and CI
    vlon_matrix = np.vstack(vlon_matrix)  # shape: (years, positions)
    vlon_mean = np.nanmean(vlon_matrix, axis=0)
    count_non_nan = np.sum(~np.isnan(vlon_matrix), axis=0)
    vlon_std = np.nanstd(vlon_matrix, axis=0, ddof=1)
    vlon_sem = np.divide(vlon_std, np.sqrt(count_non_nan), out=np.zeros_like(vlon_std), where=count_non_nan>0)
    vlon_ci95 = 1.96 * vlon_sem

    valid_mask = (~np.isnan(vlon_mean)) & (~np.isnan(vlon_ci95))
    x_mean_smooth, mean_smooth = running_mean(positions[valid_mask], vlon_mean[valid_mask], window_meters=480)
    _, ci95_smooth = running_mean(positions[valid_mask], vlon_ci95[valid_mask], window_meters=480)

    # Align lengths
    min_len = min(len(x_mean_smooth), len(mean_smooth), len(ci95_smooth))
    x_mean_smooth = x_mean_smooth[:min_len]
    mean_smooth = mean_smooth[:min_len]
    ci95_smooth = ci95_smooth[:min_len]

    # Plot mean + 95% CI
    ax.plot(x_mean_smooth, mean_smooth, color='black', label='Mean')
    ax.fill_between(x_mean_smooth,
                    mean_smooth - ci95_smooth,
                    mean_smooth + ci95_smooth,
                    color='black', alpha=0.2, label='95% CI')

    # Plot bed on secondary y axis
    ax2 = ax.twinx()
    bed_data = bed_df[transect].dropna()
    ax2.plot(bed_data['position'], bed_data['bed'], color='brown', lw=1.5, label='Bed')

    # Vertical lines for recurring positions
    for xpos in recurring_positions_per_transect[transect]:
        ax.axvline(x=xpos, color='grey', linestyle='--', alpha=0.5)

    # Titles & axis labels
    ax.set_title(transect)
    ax.set_xlabel('Position (m)')
    if i == 0:
        ax.set_ylabel('vlon (m/yr)')
    if i == len(axes) - 1:
        ax2.set_ylabel('Bed elevation (m)')

# Legend outside plots (to avoid clutter)
handles, labels = axes[-1].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=len(years)+2, bbox_to_anchor=(0.5, 1.05))

plt.tight_layout(rect=[0, 0, 1, 0.95])
#plt.show()


# In[88]:

### upon futher cleanup, we get this figure plot
### Heres a proper figure output for vlon, dvlon, bed along each transect, with vert lines for concavity change, and threshold on y

fig, axes = plt.subplots(2, 4, figsize=(22, 10), sharex=False, sharey='row')

transects = ['T2', 'M2', 'M1', 'T1']

tempyears=['2023', '2024']
# Compute consistent bed elevation axis limits
all_beds = pd.concat([bed_df[t]['bed'] for t in transects])
bed_ymin = all_beds.min()
bed_ymax = all_beds.max()

for col_idx, transect in enumerate(transects):
    # Top row — vlon
    ax_vlon = axes[0, col_idx]
    # Bottom row — dvlon, plus strain rate important values
    ax_dvlon = axes[1, col_idx]
    ax_dvlon.set_ylim(-0.01, 0.07)
    # ax_dvlon.axhline(0.01, color='black', linestyle='--', linewidth=1)
    ax_dvlon.axhline(0.015, color='black', linestyle='--', linewidth=1)

    df = tables[transect]
    pos = df['transect_position']

    # === Vlon plots ===
    vlon_matrix = []
    for year in tempyears:
        col = f'vlon{str(year)[-2:]}'
        if col in df:
            y = pd.to_numeric(df[col], errors='coerce').values
            x_smooth, y_smooth = running_mean(pos, y, window_meters=480)
            ax_vlon.plot(x_smooth, y_smooth, label=str(year), alpha=0.4)
            vlon_matrix.append(y)

    if vlon_matrix:
        vlon_matrix = np.vstack(vlon_matrix)
        vlon_mean = np.nanmean(vlon_matrix, axis=0)
        count_non_nan = np.sum(~np.isnan(vlon_matrix), axis=0)
        vlon_std = np.nanstd(vlon_matrix, axis=0, ddof=1)
        vlon_sem = np.divide(vlon_std, np.sqrt(count_non_nan), out=np.zeros_like(vlon_std), where=count_non_nan > 0)
        x_mean, y_mean = running_mean(pos, vlon_mean, window_meters=480)
        _, y_sem = running_mean(pos, vlon_sem * 1.96, window_meters=480)
        ax_vlon.plot(x_mean, y_mean, color='black', label='Mean')
        ax_vlon.fill_between(x_mean, y_mean - y_sem, y_mean + y_sem, color='black', label='95% CI', alpha=0.2)
        # handles, labels = ax_vlon.get_legend_handles_labels()
        # if handles:
        #     ax_vlon.legend()


    # === dvlon plots ===
    dvlon_matrix = []
    for year in years:
        col = f'dvlon{str(year)[-2:]}'
        if col in df:
            y = abs(pd.to_numeric(df[col], errors='coerce').values)
            x_smooth, y_smooth = running_mean(pos, y, window_meters=480)
            ax_dvlon.plot(x_smooth, y_smooth, label=str(year), alpha=0.4)
            # Final horizontal line at 25% of final mean vlon value
            final_mean_vlon = y_mean[~np.isnan(y_mean)][-1]  # last non-NaN value
            yline = 0.20 * final_mean_vlon
            ax_vlon.axhline(yline, color='grey', linestyle='--', linewidth=0.5, alpha=0.5)
            dvlon_matrix.append(y)

    if dvlon_matrix:
        dvlon_matrix = np.vstack(dvlon_matrix)
        dvlon_mean = np.nanmean(dvlon_matrix, axis=0)
        count_non_nan = np.sum(~np.isnan(dvlon_matrix), axis=0)
        dvlon_std = np.nanstd(dvlon_matrix, axis=0, ddof=1)
        dvlon_sem = np.divide(dvlon_std, np.sqrt(count_non_nan), out=np.zeros_like(dvlon_std), where=count_non_nan > 0)
        x_mean, y_mean = running_mean(pos, dvlon_mean, window_meters=480)
        _, y_sem = running_mean(pos, dvlon_sem * 1.96, window_meters=480)
        ax_dvlon.plot(x_mean, y_mean, color='black', label='Mean')
        ax_dvlon.fill_between(x_mean, y_mean - y_sem, y_mean + y_sem, color='black', alpha=0.2)

    # Bed secondary axis
    bed = bed_df[transect]
    ax2_vlon = ax_vlon.twinx()
    ax2_dvlon = ax_dvlon.twinx()
    ax2_vlon.set_ylim(bed_ymin, bed_ymax)
    ax2_dvlon.set_ylim(bed_ymin, bed_ymax)

    bed_x = bed['position']
    bed_y = bed['bed']
    bed_xspline, bed_yspline = running_mean(bed_x, bed_y, window_meters=480)
    ax2_vlon.plot(bed_xspline, bed_yspline, color='brown', linewidth=1)
    ax2_dvlon.plot(bed_xspline, bed_yspline, color='brown', linewidth=1)

    # Vertical lines for recurring positions
    for xpos in recurring_positions_per_transect[transect]:
        ax_vlon.axvline(x=xpos, color='grey', linestyle='-', linewidth=0.5)
        ax_dvlon.axvline(x=xpos, color='gray', linestyle='-', linewidth=0.5)

    # Axis labels
    if col_idx == 0:
        ax_vlon.set_ylabel('velocity (m/yr)')
        ax_dvlon.set_ylabel('|du/dy| (m/yr²)')
    if col_idx == 3:
        ax2_vlon.set_ylabel('Bed Elevation (m)')
        ax2_dvlon.set_ylabel('Bed Elevation (m)')
    else:
        ax2_vlon.tick_params(labelright=False)
        ax2_dvlon.tick_params(labelright=False)

    ax_vlon.set_title(f' {transect}')

# Final touches
# Combine legend handles from all years (from the last ax used)
handles, labels = ax_vlon.get_legend_handles_labels()

# Create a single legend above or below all plots
fig.legend(handles, labels, loc='lower center', ncol=len(years)+2, frameon=True)
plt.tight_layout(rect=[0, .03, 1, 1])
# ax.legend()
# fig.savefig("transect_vlon_dvlon.svg", format="svg")
#plt.show()


# In[89]:



## this was done manually in the notebook, but it is just the mean init positon by year csv output from earlier. 
## stats on SM intitiaion by year

import numpy as np, scipy.stats as st

# Drop the 'All' rows so only yearly values remain
df_years = summary_df[summary_df["Year"] != "All"].copy()

# Extract mean-position time series for each transect
t2_begin = df_years[df_years["Transect"] == "T2"]["MeanPosition"].astype(float).to_list()
m2_begin = df_years[df_years["Transect"] == "M2"]["MeanPosition"].astype(float).to_list()
m1_begin = df_years[df_years["Transect"] == "M1"]["MeanPosition"].astype(float).to_list()
t1_begin = df_years[df_years["Transect"] == "T1"]["MeanPosition"].astype(float).to_list()


def mean_confidence_interval(data, confidence=0.95):
    a = 1.0 * np.array(data)
    n = len(a)
    m, se = np.mean(a), st.sem(a)
    h = se * st.t.ppf((1 + confidence) / 2., n-1)
    return m, m-h, m+h

print(f"T2: {mean_confidence_interval(t2_begin)[0]:.3f},  +/-  {mean_confidence_interval(t2_begin)[0]-mean_confidence_interval(t2_begin)[1]:.3f}")
print(f"M2: {mean_confidence_interval(m2_begin)[0]:.3f},  +/-  {mean_confidence_interval(m2_begin)[0]-mean_confidence_interval(m2_begin)[1]:.3f}")
print(f"M1: {mean_confidence_interval(m1_begin)[0]:.3f},  +/-  {mean_confidence_interval(m1_begin)[0]-mean_confidence_interval(m1_begin)[1]:.3f}")
print(f"T1: {mean_confidence_interval(t1_begin)[0]:.3f},  +/-  {mean_confidence_interval(t1_begin)[0]-mean_confidence_interval(t1_begin)[1]:.3f}")

# CSV file to write
csv_file = "./velocity_analysis/transect_mean_pos_with_CI.csv"

with open(csv_file, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Transect", "MeanPosition", "CI_Lower", "CI_Upper", "CI_Width"])

    for name, arr in zip(['T2', 'M2', 'M1', 'T1'], [t2_begin, m2_begin, m1_begin, t1_begin]):
        mean, lower, upper = mean_confidence_interval(arr)
        ci_width = mean - lower
        writer.writerow([name, mean, lower, upper, ci_width])


# In[90]:


fig, axes = plt.subplots(3, 4, figsize=(22, 10), sharex=False, sharey='row')

transects = ['T2', 'M2', 'M1', 'T1']

years=[2014, 2015, 2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024]

# Compute consistent bed elevation axis limits
all_beds = pd.concat([bed_df[t]['bed'] for t in transects])
bed_ymin = all_beds.min()-100
bed_ymax = all_beds.max()+100


for col_idx, transect in enumerate(transects):
    # Top row — vlon
    ax_vlon = axes[0, col_idx]
    # middle row — dvlon
    ax_dvlon = axes[1, col_idx]
    # bottom row — bed
    ax_bed = axes[2, col_idx]

    # dvlon limits & threshold
    ax_dvlon.set_ylim(-0.01, 0.07)
    ax_dvlon.axhline(0.015, color='black', linestyle='--', linewidth=1)

    df = tables[transect]
    pos = df['transect_position']
    xmin, xmax = pos.min(), pos.max()
    ax_vlon.set_xlim(xmin,xmax)
    ax_dvlon.set_xlim(xmin,xmax)
    ax_bed.set_xlim(xmin,xmax)

    # === Vlon plots ===
    vlon_matrix = []
    for year in years:
        col = f'vlon{str(year)[-2:]}'
        if col in df:
            y = pd.to_numeric(df[col], errors='coerce').values
            x_smooth, y_smooth = running_mean(pos, y, window_meters=480)
            ax_vlon.plot(x_smooth, y_smooth, label=str(year), alpha=0.4)
            vlon_matrix.append(y)

    if vlon_matrix:
        vlon_matrix = np.vstack(vlon_matrix)
        vlon_mean = np.nanmean(vlon_matrix, axis=0)
        count_non_nan = np.sum(~np.isnan(vlon_matrix), axis=0)
        vlon_std = np.nanstd(vlon_matrix, axis=0, ddof=1)
        vlon_sem = np.divide(vlon_std, np.sqrt(count_non_nan), out=np.zeros_like(vlon_std), where=count_non_nan > 0)
        x_mean, y_mean = running_mean(pos, vlon_mean, window_meters=480)
        _, y_sem = running_mean(pos, vlon_sem * 1.96, window_meters=480)
        ax_vlon.plot(x_mean, y_mean, color='black', label='Mean')
        ax_vlon.fill_between(x_mean, y_mean - y_sem, y_mean + y_sem, color='black', label='95% CI', alpha=0.2)

    # === dvlon plots ===
    dvlon_matrix = []
    for year in years:
        col = f'dvlon{str(year)[-2:]}'
        if col in df:
            y = abs(pd.to_numeric(df[col], errors='coerce').values)
            x_smooth, y_smooth = running_mean(pos, y, window_meters=480)
            ax_dvlon.plot(x_smooth, y_smooth, label=str(year), alpha=0.4)
            # Final horizontal line at 25% of final mean vlon value
            final_mean_vlon = y_mean[~np.isnan(y_mean)][-1]
            yline = 0.20 * final_mean_vlon
            ax_vlon.axhline(yline, color='grey', linestyle='--', linewidth=0.5, alpha=0.5)
            dvlon_matrix.append(y)

    if dvlon_matrix:
        dvlon_matrix = np.vstack(dvlon_matrix)
        dvlon_mean = np.nanmean(dvlon_matrix, axis=0)
        count_non_nan = np.sum(~np.isnan(dvlon_matrix), axis=0)
        dvlon_std = np.nanstd(dvlon_matrix, axis=0, ddof=1)
        dvlon_sem = np.divide(dvlon_std, np.sqrt(count_non_nan), out=np.zeros_like(dvlon_std), where=count_non_nan > 0)
        x_mean, y_mean = running_mean(pos, dvlon_mean, window_meters=480)
        _, y_sem = running_mean(pos, dvlon_sem * 1.96, window_meters=480)
        ax_dvlon.plot(x_mean, y_mean, color='black', label='Mean')
        ax_dvlon.fill_between(x_mean, y_mean - y_sem, y_mean + y_sem, color='black', alpha=0.2)

    # === bed plots (only row 3) ===
    bed = bed_df[transect]
    bed_x = bed['position']
    bed_y = bed['bed']
    bed_xspline, bed_yspline = running_mean(bed_x, bed_y, window_meters=480)
    ax_bed.plot(bed_xspline, bed_yspline, color='brown', linewidth=2)
    ax_bed.set_ylim(bed_ymin, bed_ymax)

    # Vertical lines for recurring positions (rows 1 & 2 only)
    for xpos in recurring_positions_per_transect[transect]:
        ax_vlon.axvline(x=xpos, color='grey', linestyle='-', linewidth=0.5)
        ax_dvlon.axvline(x=xpos, color='gray', linestyle='-', linewidth=0.5)
        ax_bed.axvline(x=xpos, color='gray', linestyle='--', linewidth=0.5, alpha=0.7)

    # Axis labels
    if col_idx == 0:
        ax_vlon.set_ylabel('velocity (m/yr)')
        ax_dvlon.set_ylabel('|du/dy| (m/yr²)')
        ax_bed.set_ylabel('Bed Elevation (m)')
    ax_vlon.set_title(f' {transect}')

# Legend from last velocity axis
handles, labels = ax_vlon.get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=len(years)+2, frameon=True)

plt.tight_layout(rect=[0, .03, 1, 1])
fig.savefig("./velocity_analysis/transect_vlon_dvlon_bed(fig5).svg", format="svg")
#plt.show()


# In[ ]:




