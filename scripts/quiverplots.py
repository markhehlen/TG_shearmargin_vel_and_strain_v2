#!/usr/bin/env python
# coding: utf-8

# In[1]:


## run me in env: basemap_plot for the python packages

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from matplotlib import colorbar, colors
import matplotlib as mpl

# In[2]:


inode=pd.read_csv(r"./strain_analysis/istrain_on_nodes.csv")
ilive=pd.read_csv(r"./strain_analysis/istrain_on_itslive.csv")

bed=xr.open_dataset(r"./bed_data/bed_utm.nc")


# In[3]:


fig1, ax1 = plt.subplots()
ax1.set_title('node surface velocities')
q1=plt.quiver(inode.centerx, inode.centery, inode.vx, inode.vy, color='black', pivot='mid', width=0.002)
qk=ax1.quiverkey(q1, 0.8, 0.9, 25, r'$25 \frac{m}{a}$', labelpos='E', coordinates='figure')
plt.xlabel('Easting UTM13 S')
plt.ylabel('Norhting UTM13 S')
plt.grid()
ax1.scatter(inode.centerx, inode.centery, color='r', s=3, alpha=0.3)


# In[4]:


fig, ax = plt.subplots()
ax.set_title('ITS_LIVE surface velocities')
q=plt.quiver(ilive.centerx, ilive.centery, ilive.vx, ilive.vy, color='black', pivot='mid', width=0.002)
qkey=ax.quiverkey(q, 0.8, 0.9, 25, r'$25 \frac{m}{a}$', labelpos='E', coordinates='figure')
plt.xlabel('Easting UTM13 S')
plt.ylabel('Norhting UTM13 S')
plt.grid()
ax.scatter(ilive.centerx, ilive.centery, color='r', s=3, alpha=0.3)


# In[5]:


fig2, ax2 = plt.subplots()
ax2.set_title('axis of maximum extension from node displacement')

U_scaled= 0.5*inode.e1U * abs(inode.lambda1)
V_scaled= 0.5*inode.e1V * abs(inode.lambda1)
q2=plt.quiver(inode.centerx, inode.centery,U_scaled, V_scaled,(inode.lambda1) , headwidth=0, cmap='cool')
#qk=ax2.quiverkey(q1, 0.8, 0.9, 25, r'$25 \frac{m}{a}$', labelpos='E', coordinates='figure')
#plt.colorbar()
plt.colorbar().set_label('strain rate a-1', rotation=270)
plt.xlabel('Easting UTM13 S')
plt.ylabel('Northing UTM13 S')
plt.grid()
ax2.scatter(inode.centerx, inode.centery, color='r', s=5, alpha=0.2)


# In[6]:


## normalize colorbar
norm = mpl.colors.Normalize(vmin=min(inode.lambda1.min(), ilive.lambda1.min()),
                 vmax=max(inode.lambda1.max(), ilive.lambda1.max()))



fig3, ax3 = plt.subplots()
ax3.set_title('axis of maximum extension from ITS_LIVE')

U_scaled= 0.5*ilive.e1U * abs(ilive.lambda1)
V_scaled= 0.5*ilive.e1V * abs(ilive.lambda1)
q2=plt.quiver(ilive.centerx, ilive.centery,U_scaled, V_scaled,(ilive.lambda1) , headwidth=0, color='b', norm=norm, cmap='cool')
q2k=ax2.quiverkey(q2, 0.5, 0.5, 2, r'$2 a-1$', labelpos='E', coordinates='figure')
#plt.colorbar()
plt.colorbar().set_label('strain rate a-1', rotation=270)
plt.xlabel('Easting UTM13 S')
plt.ylabel('Norhting UTM13 S')
plt.grid()
ax3.scatter(ilive.centerx, ilive.centery, color='r', s=5, alpha=0.2)


# In[7]:


### plotting over BedMachineV3 as basemap
import cartopy.mpl.gridliner as gridliner
from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter

# good color, but not consistent for paper
import cmocean

#cbar to match with qgis:
import matplotlib.colors as mplc
# Meyers custom colors
color1 = np.array([91, 140, 164]) / 255
color2 = np.array([43, 10, 11]) / 255

meyers = mplc.LinearSegmentedColormap.from_list('custom_fade', [color1, color2])



proj=ccrs.UTM(13, southern_hemisphere=True)

fig, ax = plt.subplots(figsize=(10,10), subplot_kw={'projection':proj})
ax.coastlines()
ax.set_extent([min(ilive.centerx-500), max(ilive.centerx+500), min(ilive.centery-500), max(ilive.centery+500)], ccrs.UTM(13, southern_hemisphere=True))

x_min, x_max = min(ilive.centerx)-500, max(ilive.centerx)+500
y_min, y_max = min(ilive.centery)-500, max(ilive.centery)+500

subset = bed['Band1'].sel(x=slice(x_min, x_max), y=slice(y_min, y_max))

vmin = float(subset.min())
vmax = float(subset.max())

im=bed['Band1'].plot(
    ax=ax,
    transform=proj,
    x='x',
    y='y',
    cmap=meyers, ###'cmo.ice',
    vmin=vmin,
    vmax=vmax,
    rasterized=True,
    cbar_kwargs={
        'orientation': 'vertical',
        'shrink': 0.6,
        'pad': 0.05,
        'aspect': 40,
        'label': 'Elevation [m]'
    }
)
im.colorbar.set_label('Elevation [m]', rotation=270, labelpad=15)

# Plot quiver on the same axes (projected)
q1 = ax.quiver(
    inode.centerx, inode.centery,
    inode.vx, inode.vy,
    transform=proj,
    color='y',
    pivot='mid',
    width=0.002,
    scale_units="xy"
)

# Add quiver key
qk = ax.quiverkey(
    q1, 0.9, 1.03, 25, r'$25 \frac{m}{a}$',
    labelpos='E',
    coordinates='axes'
)

# Optional: node locations as points
ax.scatter(
    inode.centerx, inode.centery,
    transform=proj,
    color='red', s=3, alpha=0.3
)

# Add labels and grid (not projection-aware — purely visual)
ax.set_title('Node Surface Velocities')

plt.grid(True)
ax.set_xlabel('Easting (UTM13S)')
ax.set_ylabel('Northing (UTM13S)')

#plt.show()


# In[8]:


import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import cartopy.crs as ccrs
import numpy as np
import matplotlib.ticker as mticker

proj = ccrs.UTM(13, southern_hemisphere=True)

fig = plt.figure(figsize=(10, 5))
gs = gridspec.GridSpec(1, 3, width_ratios=[1, 1, 0.05], wspace=0.15)

axes = [fig.add_subplot(gs[0], projection=proj),
        fig.add_subplot(gs[1], projection=proj)]

x_min, x_max = float(min(ilive.centerx))-500, float(max(ilive.centerx))+500
y_min, y_max = float(min(ilive.centery))-500, float(max(ilive.centery))+500
subset = bed['Band1'].sel(x=slice(x_min, x_max), y=slice(y_min, y_max))
vmin = float(subset.min())
vmax = float(subset.max())

im_for_cbar = None

for i, (ax, vx, vy, title, cx, cy) in enumerate([
    (axes[0], inode.vx, inode.vy, "Node Surface Velocities", inode.centerx, inode.centery),
    (axes[1], ilive.vx, ilive.vy, "ITS_LIVE Surface Velocities", ilive.centerx, ilive.centery)
]):
    ax.coastlines()
    ax.set_extent([x_min, x_max, y_min, y_max], crs=proj)

    # Plot raster
    im = bed['Band1'].plot(ax=ax, rasterized=True, x='x', y='y',
                           cmap=meyers, vmin=vmin, vmax=vmax, add_colorbar=False)
    im_for_cbar = im

    # Quiver arrows
    # q = ax.quiver(cx, cy, vx, vy, transform=proj, color='w', pivot='mid', width=0.003, scale_units="xy")
    q = ax.quiver(cx, cy, vx, vy, transform=proj, color='w', pivot='mid', width=0.003, scale=200, scale_units="width")
    ax.quiverkey(q, 0.95, 1.04, 25, r'$25 \frac{m}{a}$', color='black', labelpos='E', coordinates='axes')

    # Scatter points
    ax.scatter(cx, cy, transform=proj, color='red', s=3, alpha=0.2)
    ax.set_title(title)

    # Grid lines (without attempting labels)
    gl = ax.gridlines(draw_labels=False, crs=proj, linestyle='--', color='grey', alpha=0.5)
    gl.xlocator = mticker.MultipleLocator(1000)
    gl.ylocator = mticker.MultipleLocator(1000)

    # Manually handle axis labels and ticks
    if i == 0:
        ax.set_ylabel("Northing (UTM13S)")
        ax.set_xticks(np.arange(x_min+55-500, x_max+1, 1000))
        ax.set_yticks(np.arange(y_min, y_max+1, 1000))
        ax.set_xlabel("Easting (UTM13S)")
    else:
        ax.set_yticks([])      # no y-axis ticks on second plot
        ax.set_ylabel("")      # no y-axis label
        ax.set_xticks(np.arange(x_min+55-500, x_max+1, 1000))
        ax.set_yticks(np.arange(y_min, y_max+1, 1000))
        ax.set_yticklabels([])
        ax.set_xlabel("Easting (UTM13S)")

    for tick in ax.get_xticklabels():
        tick.set_rotation(45)
        tick.set_horizontalalignment('right')

# Colorbar
fig.subplots_adjust(right=0.93)
cbar_ax = fig.add_axes([0.92, 0.3, 0.02, 0.4])
cbar = fig.colorbar(im_for_cbar, cax=cbar_ax)
cbar.set_label('Elevation [m]', rotation=270, labelpad=15)

#
# plt.setp(ax.get_xticklabels(), rotation=45, ha='right')

fig.savefig(r"./strain_analysis/vel_quiv.svg", format="svg",
            bbox_inches='tight', pad_inches=0.1)


# In[9]:


## get some basic R2 values on velocity magntiude, and component magnitude 
#### -- smaller errors in the slow moving area mean less as absolute error is small I guess

inode_v= np.sqrt(inode.vx**2+inode.vy**2)
ilive_v=np.sqrt(ilive.vx**2+ilive.vy**2)
from scipy import stats
res = stats.linregress(inode_v, ilive_v)
print(f"R-squared: {res.rvalue**2:.6f}")

res_x=stats.linregress(inode.vx, ilive.vx)
print(f"R-squared: {res_x.rvalue**2:.6f}")
res_y=stats.linregress(inode.vy, ilive.vy)
print(f"R-squared: {res_y.rvalue**2:.6f}")


res



# In[10]:


## next up lets look at the angles

def get_azimuth(vx, vy):
    angle=0
    azi=[]
    for i in range(len(vx)):
        ang=np.atan2(vy[i],vx[i])
        az= (np.pi/2 - ang) % (2*np.pi)
        azi.append(az)
    return azi

node_az=get_azimuth(inode.vx, inode.vy)
live_az=get_azimuth(ilive.vx, ilive.vy)

res_az=stats.linregress(node_az, live_az)
print(f"R-squared: {res_az.rvalue**2:.6f}")
print(res_az)


# Convert lists to numpy arrays (if they aren't already)
node_az = np.array(node_az)
live_az = np.array(live_az)

# Compute angular difference (modulo 2pi to keep in [0, 2pi))
diff_az = (live_az - node_az) % (2 * np.pi)

# Optional: If you want signed smallest difference in [-pi, pi):
diff_az_signed = (diff_az + np.pi) % (2 * np.pi) - np.pi
# #__________________________________________


## roseplot
num_bins = 36*2  # 5° bins (since 360/72=5)
bins = np.linspace(0, 2 * np.pi, num_bins + 1)
width = (2 * np.pi) / num_bins

fig, axes = plt.subplots(1, 3, subplot_kw={'polar': True}, figsize=(12, 6))

for ax, az, title in zip(
    axes,
    [node_az, live_az, diff_az_signed],
    ["Node Azimuth", "ITS_LIVE Azimuth", "Difference"]
):
    counts, _ = np.histogram(az, bins=bins)
    bars = ax.bar(bins[:-1], counts, width=width, align='edge', edgecolor='k')
    for bar in bars:
        bar.set_alpha(0.7)

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_title(title)

plt.tight_layout()
fig.savefig(r"./strain_analysis/vel_rose.svg", format="svg",bbox_inches='tight', pad_inches=0.1)
#plt.show()


# In[11]:


count=0
for i in range(len(diff_az_signed)):

    if (diff_az_signed*180/np.pi<15)[i]:
        count+=1

print('number of points where angle < 15 deg:', count, 'of',len(diff_az_signed) )


# In[12]:


node_az[diff_az_signed*180/np.pi<15]
live_az[diff_az_signed*180/np.pi<15]
res_stream_az=stats.linregress(node_az[diff_az_signed*180/np.pi<15], live_az[diff_az_signed*180/np.pi<15])
print(f"R-squared: {res_stream_az.rvalue**2:.6f}")
res_stream_az

### still a poor R2 with the instream angles though


# In[13]:


## MAXIMUM Extension

# Define map projection
proj = ccrs.UTM(zone=13, southern_hemisphere=True)

fig2, ax2 = plt.subplots(figsize=(10,10), subplot_kw={'projection': proj})
ax2.set_title('Axis of Maximum Extension from Node Displacement')
ax2.coastlines()

# Set spatial extent if desired
x_min, x_max = min(ilive.centerx), max(ilive.centerx)
y_min, y_max = min(ilive.centery), max(ilive.centery)
ax2.set_extent([x_min, x_max, y_min, y_max], crs=proj)

## Basemap
im=bed['Band1'].plot(
    ax=ax2,
    transform=proj,
    x='x',
    y='y',
    cmap='cmo.ice',
    vmin=vmin,
    vmax=vmax,
    cbar_kwargs={
        'orientation': 'vertical',
        'shrink': 0.6,
        'pad': 0.1,
        'aspect': 40,
        'label': 'Elevation [m]'
    }
)

# Access colorbar and rotate label
im.colorbar.set_label('Elevation [m]', rotation=270, labelpad=15)

# Scale strain-rate vector components

scale_factor=3e4

U_scaled = scale_factor * inode.e1U * abs(inode.lambda1)
V_scaled = scale_factor * inode.e1V * abs(inode.lambda1)

# Quiver with colormap based on lambda1

q2 = ax2.quiver(
    inode.centerx, inode.centery,
    U_scaled, V_scaled,
    inode.lambda1,
    transform=proj,
    cmap='cool',
    scale=1,
    scale_units='xy',
    pivot='mid',
    headwidth=0
)

# Add colorbar tied to the quiver plot
cb = plt.colorbar(q2, ax=ax2, shrink=0.7, pad=0.11)
cb.set_label('Strain rate a$^{-1}$', rotation=270, labelpad=15)

# Optional: scatter background nodes
ax2.scatter(
    inode.centerx, inode.centery,
    transform=proj,
    color='red', s=5, alpha=0.2
)

# Axis labels (note: for projected plots these are mostly cosmetic)
plt.xlabel('Easting UTM13 S')
plt.ylabel('Northing UTM13 S')
plt.grid(True)

#plt.show()


# In[14]:


import matplotlib as mpl

proj = ccrs.UTM(zone=13, southern_hemisphere=True)

fig = plt.figure(figsize=(18, 9))
gs = gridspec.GridSpec(1, 2, width_ratios=[1, 1], wspace=0.05)
fig.subplots_adjust(left=0.15, right=0.85, top=0.85, bottom=0.15)
# fig.subplots_adjust(left=0.08, right=0.88, top=0.92, bottom=0.1)

# Common extent and bed subset
x_min, x_max = float(min(ilive.centerx)), float(max(ilive.centerx))
y_min, y_max = float(min(ilive.centery)), float(max(ilive.centery))
bed_subset = bed['Band1'].sel(x=slice(x_min, x_max), y=slice(y_min, y_max))
vmin, vmax = float(bed_subset.min()), float(bed_subset.max())

scale_factor = 3e4

# ==== LEFT PLOT (inode) ====
ax0 = fig.add_subplot(gs[0], projection=proj)
ax0.set_extent([x_min, x_max, y_min, y_max], crs=proj)
ax0.coastlines()
ax0.set_title("Node Maximum Extension", fontsize=14, pad=12)

im0 = bed_subset.plot(ax=ax0, transform=proj, x='x', y='y',
                      cmap=meyers, vmin=vmin, vmax=vmax, add_colorbar=False)

U0 = scale_factor * inode.e1U * abs(inode.lambda1)
V0 = scale_factor * inode.e1V * abs(inode.lambda1)
q0 = ax0.quiver(inode.centerx, inode.centery,
                U0, V0, inode.lambda1,
                transform=proj, cmap='cool',
                scale=1, scale_units='xy', pivot='mid', headwidth=0)

ax0.scatter(inode.centerx, inode.centery,
            transform=proj, color='red', s=5, alpha=0.2)
ax0.set_xlabel('Easting (UTM13S)')
ax0.set_ylabel('Northing (UTM13S)')
ax0.grid(True)

# ==== RIGHT PLOT (ilive) ====
ax1 = fig.add_subplot(gs[1], projection=proj)
ax1.set_extent([x_min, x_max, y_min, y_max], crs=proj)
ax1.coastlines()
ax1.set_title("ITS_LIVE Maximum Extension", fontsize=14, pad=12)

im1 = bed_subset.plot(ax=ax1, transform=proj, x='x', y='y',
                      cmap=meyers, vmin=vmin, vmax=vmax, add_colorbar=False)

U1 = scale_factor * ilive.e1U * abs(ilive.lambda1)
V1 = scale_factor * ilive.e1V * abs(ilive.lambda1)
q1 = ax1.quiver(ilive.centerx, ilive.centery,
                U1, V1, ilive.lambda1,
                transform=proj, cmap='cool',
                scale=1, scale_units='xy', pivot='mid', headwidth=0)

ax1.scatter(ilive.centerx, ilive.centery,
            transform=proj, color='red', s=5, alpha=0.2)
ax1.set_xlabel('Easting (UTM13S)')
ax1.set_ylabel('Northing (UTM13S)')
ax1.grid(True)

# ==== SHORT COLORBARS ====
# Position them manually: [left, bottom, width, height]
# Here height=0.4 means 40% of figure height, centered vertically

# Bed elevation cbar
cbar_bed_ax = fig.add_axes([0.92, 0.30, 0.015, 0.4])
cbar_bed = plt.colorbar(im1, cax=cbar_bed_ax)
cbar_bed.set_label('Elevation [m]', rotation=270, labelpad=15)

# Quiver strain rate cbar
lambda_min = min(float(inode.lambda1.min()), float(ilive.lambda1.min()))
lambda_max = max(float(inode.lambda1.max()), float(ilive.lambda1.max()))
norm = mpl.colors.Normalize(vmin=lambda_min, vmax=lambda_max)
sm = mpl.cm.ScalarMappable(cmap='cool', norm=norm)
sm.set_array([])

cbar_strain_ax = fig.add_axes([0.98, 0.30, 0.015, 0.4])
cbar_strain = plt.colorbar(sm, cax=cbar_strain_ax)
cbar_strain.set_label('Strain rate a$^{-1}$', rotation=270, labelpad=15)


plt.#show()


# In[15]:


### THE STRAIN RATE PLOT!

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import cartopy.crs as ccrs
import numpy as np
import matplotlib as mpl

# Set projection
proj = ccrs.UTM(zone=13, southern_hemisphere=True)

# Create figure and GridSpec
fig = plt.figure(figsize=(18, 9))
gs = gridspec.GridSpec(1, 2, width_ratios=[1, 1], wspace=0.08, figure=fig)
fig.subplots_adjust(left=0.07, right=0.87, top=0.93, bottom=0.1)


# Common extent and bed subset
x_min, x_max = np.floor(float(min(ilive.centerx))-500)-444, np.ceil(float(max(ilive.centerx))+500)+125
y_min, y_max = float(min(ilive.centery))-500, float(max(ilive.centery))+500
lambda_min = min(float(inode.lambda1.min()), float(ilive.lambda1.min()))
lambda_max = max(float(inode.lambda1.max()), float(ilive.lambda1.max()))
norm = mpl.colors.Normalize(vmin=lambda_min, vmax=lambda_max)
bed_subset = bed['Band1'].sel(x=slice(x_min, x_max+400), y=slice(y_min-400, y_max))
vmin, vmax = float(bed_subset.min()), float(bed_subset.max())

scale_factor = 3e4

# Dummy vector field for quiver (replace with your inode/ilive data)
U0 = scale_factor * inode.e1U * abs(inode.lambda1)
V0 = scale_factor * inode.e1V * abs(inode.lambda1)

# Left plot____________________________nodes
ax0 = fig.add_subplot(gs[0], projection=proj)
ax0.set_extent([x_min, x_max, y_min, y_max], crs=proj)
ax0.coastlines()
im0 = bed_subset.plot(ax=ax0, transform=proj, rasterized=True, x='x', y='y',
                      cmap=meyers, vmin=vmin, vmax=vmax, add_colorbar=False)
q0 = ax0.quiver(inode.centerx, inode.centery, U0, V0, inode.lambda1, transform=proj, cmap='Reds', norm=norm, scale=1, scale_units='xy', pivot='mid', headwidth=0)
ax0.scatter(inode.centerx, inode.centery, transform=proj, color='red', s=5, alpha=0.2)

ax0.set_title("Node Maximum Extension", fontsize=14, pad=20)
ax0.set_xlabel("Easting (UTM13S)", labelpad=12)
ax0.set_ylabel("Northing (UTM13S)", labelpad=12)
ax0.grid(True, alpha=0.25)

# Set ticks explicitly so labels show
xticks = np.linspace(x_min, x_max, int((x_max-x_min)/1000)+1)
yticks = np.linspace(y_min, y_max, int((x_max-x_min)/1000)+1)
ax0.set_xticks(xticks, crs=proj)
ax0.set_yticks(yticks, crs=proj)
ax0.tick_params(labelsize=10)
ax0.quiverkey(q0, 0.9, 1.04, 0.02*3e4, r'$0.02 a^{-1}$', color='black', labelpos='E', coordinates='axes')

# Right plot_________________________________itslive
ax1 = fig.add_subplot(gs[1], projection=proj)
ax1.set_extent([x_min, x_max, y_min, y_max], crs=proj)
ax1.coastlines()
im1 = bed_subset.plot(ax=ax1, transform=proj,rasterized=True, x='x', y='y', cmap=meyers, vmin=vmin, vmax=vmax, add_colorbar=False)
U1 = scale_factor * ilive.e1U * abs(ilive.lambda1)
V1 = scale_factor * ilive.e1V * abs(ilive.lambda1)
q1 = ax1.quiver(inode.centerx, inode.centery, U1, V1, ilive.lambda1, transform=proj, cmap='Reds', norm=norm, scale=1, scale_units='xy', pivot='mid', headwidth=0)
ax1.scatter(inode.centerx, inode.centery, transform=proj, color='red', s=5, alpha=0.2)

ax1.set_title("ITS_LIVE Maximum Extension", fontsize=14, pad=20)
ax1.set_xlabel("Easting (UTM13S)", labelpad=12)
# ax1.set_ylabel("Northing (UTM13S)", labelpad=12)
ax1.grid(True, alpha=0.25)

# Set ticks explicitly so labels show
ax1.set_xticks(xticks, crs=proj)
ax1.set_yticks(yticks, crs=proj)
ax1.set_ylabel("")
ax1.set_yticklabels([])
ax1.tick_params(labelbottom=True, labelleft=False, labelsize=10)
ax1.quiverkey(q1, 0.9, 1.04, 0.02*3e4, r'$0.02 a^{-1}$', color='black', labelpos='E', coordinates='axes')

# Manual colorbars (adjust placement as you like)
cax_bed = fig.add_axes([0.9, 0.2, 0.015, 0.6])
cbar_bed = fig.colorbar(im0, cax=cax_bed)
cbar_bed.set_label("Elevation [m]", rotation=270, labelpad=15)

cax_strain = fig.add_axes([0.97, 0.2, 0.015, 0.6])
cbar_strain = fig.colorbar(q1, cax=cax_strain)
cbar_strain.set_label("Strain rate a$^{-1}$", rotation=270, labelpad=15)

fig.savefig(r"./strain_analysis/strain_quiv.svg", format="svg", bbox_inches='tight', pad_inches=0.1)

# plt.#show()


# In[16]:


## robot attemps to get the plots to match in font and size
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import cartopy.crs as ccrs
import matplotlib as mpl
import numpy as np

proj = ccrs.UTM(13, southern_hemisphere=True)

# Figure and GridSpec (same dimensions as strain plot)
fig = plt.figure(figsize=(18, 9))
gs = gridspec.GridSpec(1, 2, width_ratios=[1, 1], wspace=0.08, figure=fig)
fig.subplots_adjust(left=0.07, right=0.87, top=0.93, bottom=0.1)

# Common extent
x_min, x_max = float(min(ilive.centerx))-500, float(max(ilive.centerx))+500
y_min, y_max = float(min(ilive.centery))-500, float(max(ilive.centery))+500

# Bed raster subset
subset = bed['Band1'].sel(x=slice(x_min, x_max), y=slice(y_min, y_max))
vmin, vmax = float(subset.min()), float(subset.max())

# Scale factor for arrows
scale_factor = 200.0

# Prepare ticks
x_spacing = 1000
y_spacing = 1000
x_start = np.floor(x_min / x_spacing) * x_spacing
y_start = np.floor(y_min / y_spacing) * y_spacing
xticks = np.arange(x_start, x_max + 1, x_spacing)
yticks = np.arange(y_start, y_max + 1, y_spacing)

for i, (data, cx, cy, title) in enumerate([
    (inode, inode.centerx, inode.centery, "Node Surface Velocities"),
    (ilive, ilive.centerx, ilive.centery, "ITS_LIVE Surface Velocities")
]):
    ax = fig.add_subplot(gs[i], projection=proj)
    ax.set_extent([x_min, x_max, y_min, y_max], crs=proj)
    ax.coastlines()
    
    # Raster
    im = bed['Band1'].plot(ax=ax, transform=proj, rasterized=True,
                           x='x', y='y', cmap=meyers, vmin=vmin, vmax=vmax,
                           add_colorbar=False)
    
    # Quiver
    q = ax.quiver(cx, cy, data.vx, data.vy,
                  transform=proj, color='w', pivot='mid', width=0.003, scale=200, scale_units='width')
    
    # Scatter points
    ax.scatter(cx, cy, transform=proj, color='red', s=5, alpha=0.2)
    
    # Title and axis labels
    ax.set_title(title, fontsize=14, pad=20)
    ax.set_xlabel("Easting (UTM13S)", labelpad=12)
    if i == 0:
        ax.set_ylabel("Northing (UTM13S)", labelpad=12)
    else:
        ax.set_ylabel("")
        ax.set_yticklabels([])

    # Gridlines with nice spacing
    gl = ax.gridlines(draw_labels=False, linestyle='--', color='grey', alpha=0.5)
    import matplotlib.ticker as mticker
    gl.xlocator = mticker.MultipleLocator(x_spacing)
    gl.ylocator = mticker.MultipleLocator(y_spacing)
    
    # Ticks
    ax.set_xticks(xticks, crs=proj)
    ax.set_yticks(yticks, crs=proj)
    ax.tick_params(labelsize=10)
    plt.setp(ax.get_xticklabels(), rotation=0, ha='center')
    
    # Quiver key (scaled consistently)
    ax.quiverkey(q, 0.9, 1.04, 25, rf'$25 \frac{{m}}{{a}}$', color='black', labelpos='E', coordinates='axes')

# Colorbar
cax = fig.add_axes([0.88, 0.2, 0.015, 0.6])
cbar = fig.colorbar(im, cax=cax)
cbar.set_label('Elevation [m]', rotation=270, labelpad=15)

#fig.savefig(r"C:\Cambridge\strain_paper\quiv_fig\vel_quiv_robot.svg",
 #           format="svg", bbox_inches='tight', pad_inches=0.1)


# In[17]:


res_lamb=stats.linregress(inode.lambda1, ilive.lambda1)
print(res_lamb.rvalue**2)
res_lamb


# In[18]:


res_lamb2=stats.linregress(inode.lambda2, ilive.lambda2)
res_lamb2.rvalue**2
res_lamb2


# In[19]:


node_st_az=get_azimuth(inode.e1U, inode.e1V)
live_st_az=get_azimuth(ilive.e1U, ilive.e1V)

res_st_az=stats.linregress(node_st_az, live_st_az)
print(f"R-squared: {res_st_az.rvalue**2:.6f}")


# Convert lists to numpy arrays (if they aren't already)
node_st_az = np.array(node_st_az)
live_st_az = np.array(live_st_az)

# Compute angular difference (modulo 2pi to keep in [0, 2pi))
diff_st_az = (live_st_az - node_st_az) % (2 * np.pi)

# Optional: If you want signed smallest difference in [-pi, pi):
diff_st_az_signed = (diff_st_az + np.pi) % (2 * np.pi) - np.pi
# #__________________________________________


## roseplot
num_bins = 36*2  # 5° bins (since 360/72=5)
bins = np.linspace(0, 2 * np.pi, num_bins + 1)
width = (2 * np.pi) / num_bins

fig, axes = plt.subplots(1, 3, subplot_kw={'polar': True}, figsize=(12, 6))

for ax, az, title in zip(
    axes,
    [node_st_az, live_st_az, diff_st_az_signed],
    ["Node Extension Azimuth", "ITS_LIVE Extension Azimuth", "Difference"]
):
    counts, _ = np.histogram(az, bins=bins)
    bars = ax.bar(bins[:-1], counts, width=width, align='edge', edgecolor='k')
    for bar in bars:
        bar.set_alpha(0.7)

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_title(title)

plt.tight_layout()
fig.savefig(r"./strain_analysis/strainRose.svg", format="svg",bbox_inches='tight', pad_inches=0.1)
#plt.show()


# In[20]:


np.mean(abs(inode.lambda1-ilive.lambda1))


# In[21]:


# diff_st_az_signed*180/np.pi>90

count = 0
for value in diff_st_az_signed*180/np.pi:
    if 30 <= value <= 60:
      count += 1
    elif 120<= value<=150:
        count+=1


print('number of points where angle < 15 deg:', count, 'of',len(diff_st_az_signed*180/np.pi>90) )


# In[22]:


count=0
for value in diff_st_az_signed*180/np.pi:
    if value>15:
        count+=1

count


# In[ ]:




