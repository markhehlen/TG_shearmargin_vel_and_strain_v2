#!/usr/bin/env python
# coding: utf-8

# The purpose of this code is to establish a juyter notebook that calculates strain and strain ellipses given three colinear GNSS station measurements. This can then be used as a callable function for which to iterate over a large product of field measurement sites, in particular, the 2023-2024 ITGC TIME offsets of seismic nodes on the eastern shear margin of Thwaites Glacier, Antarctica. 
# 

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import math


# In[2]:


## make definitions from data
# file=r"C:\Cambridge\Antarctica_23-34\T2\processed_resurvey\resurvey_gpstime_joined.csv"
file=r"./field_data/resurvey_gpstime_joined_corrected.csv"
#fileout= r"processed_vel_corr.csv"
# fileout= r"processed.csv"
fileout=r'processed_itslive_corr.csv'

## this is the output file that takes the gps time corrected data and gets us the velocities at the nodes
#survey_out=r"C:\Cambridge\Antarctica_23-34\T2\processed_resurvey\resurvey_gpstime_joined_with_vel_and_errors.csv"
survey_out=r"./field_data/resurvey_gpstime_joined_with_vel_and_errors_itslivecorr.csv"


### load data, replace horizonal error NaN with 4 cm
data = pd.read_csv(file)
data['HRMS']=data['HRMS'].fillna(0.04)
data['final_HRMS']=data['final_HRMS'].fillna(0.04)
data=data.sort_values(['Name']).reset_index(drop=True)
data
#with pd.option_context('display.max_rows', 5, 'display.max_columns', None): 
#    display(data)


# In[3]:


## initialize new columns to calculate necessary values
data['vx'] = ""
data['vx_err']=""
data['vx_offset']=""
data['vx_off>err']=""
data['vy']=""
data['vy_err']=""
data['vy_offset']=""
data['vy_off>err']=""


# In[4]:


##  `df.loc[row_indexer, "col"] = values`

for i in range(len(data)):
    ## x velocity in m a-1
    data.loc[i,'vx']= ((data.loc[i,'final_Easting'] - data.loc[i,'Easting'])/(data.loc[i,'final_gps_time'] - data.loc[i,'gps_time']))*3600*24*365.25
    # shovel and node error plus gnss error -- needs NAN check for numpy
    data.loc[i,'vx_err']= 0.091+data.loc[i,'final_HRMS']+data.loc[i,'HRMS']
    ## total offset in x for comparison
    data.loc[i,'vx_offset']= (data.loc[i,'final_Easting'] - data.loc[i,'Easting'])
    ## offset > error check
    data.loc[i,'vx_off>err']= abs(float(data['vx_offset'][i])) > abs(float(data['vx_err'][i]))
    ## y velocity in m a-1
    data.loc[i,'vy']= ((data.loc[i,'final_Northing'] - data.loc[i,'Northing'])/(data.loc[i,'final_gps_time'] - data.loc[i,'gps_time']))*3600*24*365.25
    # shoevel and node error plus gnss error -- needs NAN check for numpy
    data.loc[i,'vy_err']=0.091+data.loc[i,'final_HRMS']+data.loc[i,'HRMS']
    # total offset in y for comparison
    data.loc[i,'vy_offset']= (data.loc[i,'final_Northing'] - data.loc[i,'Northing'])
    ## offset > error check
    data.loc[i,'vy_off>err']=abs(float(data['vy_offset'][i])) > abs(float(data['vy_err'][i]))


# In[5]:


#with pd.option_context('display.max_rows', 20, 'display.max_columns', None): 
#    display(data)


# In[6]:


dist=[]
for n in range(len(data)):
    dist.append(np.sqrt(data.vx_offset[n]*data.vx_offset[n]+data.vy_offset[n]*data.vy_offset[n]))

max(dist)


# In[7]:


data.to_csv(survey_out, index =False)


# In[8]:


### here i need to build a sequencer that gives out a non-colinear triangle of nodes as long as those nodes have both a valid vx_off> err and vy_off>eff

## first lets examine these data for displacement > uncertainty 

bad_data=(data[(data['vx_off>err']==False) | (data['vy_off>err']==False)])

good_data=(data[(data['vx_off>err']==True) & (data['vy_off>err']==True)])


# In[9]:


### this is a plot of the data for which the displacement is greater than the measurement error. IE we are certain that they moved. 

xval = good_data.Easting
yval= good_data.Northing
area=(good_data.HRMS+good_data.final_HRMS+0.091)*100
plt.scatter(xval,yval,s=area, alpha=0.5)
plt.scatter(bad_data.Easting, bad_data.Northing, s=(bad_data.HRMS+bad_data.final_HRMS+0.091)*100, alpha=0.5)
# plt.annotate(range(len(data.index)), (data.Easting, data.Northing))
plt.show()


# In[10]:


### we can return to that uncertainty after everything is calculated and look at the total strain uncertainities, then decide what to throw out


# In[11]:


## lets build a list of nodes to use for triangles in the Cronin strain calculations
tri=[]

for i in range(len(data)):
    ## bottom row, line 11000, counting up
    if i <10:
       tri.append([i,i+1,(i*2)+12])
    ## denser grid, lines 13, 15, 17, 19, counting up (left triangles inside the grid)
    elif (i>10) & (i<73):
        if (i==31) | (i==52) | (i==73):
            continue
        else:
            tri.append([i,i+1,i+22])
    ## denser grid, counting down (right side triangles inside the grid)
    if (i>31) & (i<94):
        if (i==52) | (i== 73) | (i==94):
            continue
        else:
            tri.append([i, i+1,i-21]) 
    ## top row, line 21000, couting down
    if (i > 94) & (i<105):
        tri.append([i,i+1, 75 + (2*(i-95))])


## add the four quadrants (as 8 triangles) plus the whole grid (as 4 triangles)
## this makes the data very messy to visualize, and also assumes the whole triangle has the same strain


# tri.append([0,5,32])
# tri.append([5,32,42])
# tri.append([5,42,52])
# tri.append([5,10,52])
# tri.append([53,63,100])
# tri.append([53,95,100])
# tri.append([63,73,100])
# tri.append([73,100,105])
# tri.append([0,10,95])
# tri.append([10,95,105])
# tri.append([0,95,105])
# tri.append([0,10,105])

### ITSLIVE BASEMAP FOR OUTPUT FIGURE-------------------------------------------------------
import rioxarray # for reading GeoTIFF

import matplotlib.colors as mcolors

# Define colorbar to match QGIS outputs
bounds = [1, 10, 50, 500, 1000, 4900]
colors = ["white", "blue", "green", "yellow", "orange", "red"]

# Create custom colormap
cmap = mcolors.LinearSegmentedColormap.from_list("custom_velmap", list(zip(np.linspace(0,1,len(colors)), colors)))

# Create log normalization
norm = mcolors.LogNorm(vmin=1, vmax=4900)
## load data
##basemap= rioxarray.open_rasterio("C:/Cambridge/Data/ITS_LIVE/its_live_velmag_utm13s.tif")
ds=rioxarray.open_rasterio("./itslive/rotated_utm13s/v_2024_utm.nc")
basemap= ds[0]
basemap = basemap.rio.write_crs("EPSG:32713")
basemap_clipped = basemap.rio.clip_box(
    minx=data.Easting.min()-500,
    miny=data.Northing.min()-500,
    maxx=data.Easting.max()+500,
    maxy=data.Northing.max()+500
)

## setup figure
fig, ax = plt.subplots(figsize=(10,5))

basemap_clipped.plot(ax=ax, cmap=cmap, norm=norm, add_colorbar=False)

# restrict extent to your working area
ax.set_xlim(data.Easting.min()-500, data.Easting.max()+500)
ax.set_ylim(data.Northing.min()-500, data.Northing.max()+500)

def connectpoints(x,y,p1,p2):
    x1, x2 = x[p1], x[p2]
    y1, y2 = y[p1], y[p2]
    ax.plot([x1,x2],[y1,y2],'k-')
    ax.set_xlabel('Easting, UTM 13S')
    ax.set_ylabel('Northing, UTM 13S')
    ax.set_title('Seismic Node Displacement Uncertainty')

for j in range(len(tri)):
    #plt.plot([data.Easting[i[0]]:data.Easting[i[1]]], [data.Northing[i[0]]:data.Northing[i[1]]],'ro-')
    connectpoints(data.Easting, data.Northing, tri[j][0],tri[j][1])
    connectpoints(data.Easting, data.Northing, tri[j][1],tri[j][2])
    connectpoints(data.Easting, data.Northing, tri[j][0],tri[j][2])

# fig, ax = plt.subplots()
ax.plot(bad_data.Easting,bad_data.Northing, 'o', color='grey', markeredgecolor='black', label="low certainty of displacement")
ax.plot(good_data.Easting,good_data.Northing, 'o', color='black', markeredgecolor='black', label="high certainty of displacement")
# plt.legend(['ro','bo'], ['low certainity','high certainty'])

## base station
ax.plot(540683.474, 1507305.308999, '*', markersize=15, color='black', markeredgecolor='white', label="base station")

ax.legend(loc='upper left')

# Add colorbar manually
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm._A = []  # needed for ScalarMappable with no data
cbar = fig.colorbar(sm, ax=ax)

# Set ticks
cbar.set_ticks([1, 10, 50,100, 500, 1000, 4900])
cbar.set_ticklabels(["0", "10", "50", "100","500", "1000", ">4000"])
cbar.set_label("ITS_LIVE Velocity Magntidue m a-1", rotation=270)


# ax.set_xticks(np.arange(537500, 544000, 500))
# ax.set_yticks(np.arange(1505000, 15100000, 500))
# ax.grid(which='both')
ax.grid()

import matplotlib.ticker as mticker
ax.yaxis.set_major_formatter(mticker.ScalarFormatter(useOffset=False))
ax.ticklabel_format(style='plain', axis='y')
plt.setp(ax.get_yticklabels(), rotation=90, va='center')
# plt.show()
plt.savefig('./strain_analysis/node_strain_triangles.png')

plt.savefig("./strain_analysis/node_strain_uncertainty.png", dpi=300)


# -  Step 1: aquire data
# 
# we want the following data for three adjcent and non-colinear GNSS measurements (a triangle)
# 
# -  UTM easting (m)
# -  UTM northing (m)
# -  E Velocity (m a-1)
# -  E Vel Uncertainty (m a-1)
# -  N Velocity (m a-1)
# -  N Vel Uncertainty (m a-1)
# 
# for this we can either turn this into a function that is called, or hand build a interation loop to choose and extract data from the GNSS displacements here. 

# In[12]:


### this is the iterative part. for index a,b,c, define 
def load_data(triangle):
    station=pd.DataFrame(columns=['node','easting','eastingerror','eastingvelocity','northing','northingerror','northingvelocity'])

    for i in triangle:
        station.loc[i]=[i, data['Easting'][i], data['vx_err'][i], data['vx'][i], data['Northing'][i],data['vy_err'][i],data['vy'][i]]

    station = station.reset_index(drop=True)
    return station


# In[12]:


### for the three stations, pull the data associated with starting location, x/y velocity, and error
def set_values(station):
    L1x = station.easting[0]
    L1xe = station.eastingerror[0]
    L1dx = station.eastingvelocity[0]
    L1y = station.northing[0]
    L1ye = station.northingerror[0]
    L1dy = station.northingvelocity[0]
    
    L2x = station.easting[1]
    L2dx = station.eastingvelocity[1]
    L2xe = station.eastingerror[1]
    L2y = station.northing[1]
    L2dy =station.northingvelocity[1]
    L2ye = station.northingerror[1]
    
    L3x = station.easting[2]
    L3dx =station.eastingvelocity[2]
    L3xe = station.eastingerror[2]
    L3y = station.northing[2]
    L3dy =station.northingvelocity[2]
    L3ye = station.northingerror[2]

    return [L1x, L1xe, L1dx, L1y, L1ye, L1dy, L2x, L2dx, L2xe, L2y, L2dy, L2ye, L3x, L3dx, L3xe, L3y, L3dy, L3ye]


# In[ ]:





# -  Step 2: find the center of the triangle
# 
# $\Sigma$ x_coords / 3
# 
# $\Sigma$ y_coords / 3
# 
# -  Step 3: transform the three points into a coordinate system where center point is the origin
# 
# substract the coordinates of the center from each point (and the center point)

# In[13]:


def define_center(L1x, L2x, L3x, L1y, L2y, L3y):
    centerx = (L1x+L2x+L3x)/3
    centery = (L1y+L2y+L3y)/3

    ## hold value for center location in UTM13S (input coordinates), for later mapping
    centerx_utm13s= centerx
    centery_utm13s= centery

## set relative coordinates
    L1x=L1x-centerx
    L1y=L1y-centery
    
    L2x=L2x-centerx
    L2y=L2y-centery
    
    L3x=L3x-centerx
    L3y=L3y-centery
    
    centerx=centerx-centerx
    centery=centery-centery ## therefore, (0,0), a relative origin.
    
    # print(centerx, centery)
    return [centerx, centery, centerx_utm13s, centery_utm13s, L1x, L1y, L2x, L2y, L3x, L3y]

    # print(centerx, centery)


# -  Step 4: make a matrix, m1
# 
# -  col 1 is x coord values
# -  col 2 is the y coord values

# In[14]:


def build_m1(L1x, L1y, L2x, L2y, L3x, L3y):
    m1 = [[L1x, L1y],[L2x, L2y],[L3x, L3y]]
    return m1


# -  Step 5: use these values to fill in the values of another matrix, m2
# 
# 
# 
# $$
# \left [
# \begin{matrix}
# 1 & 0 & -y_{01} & x_{01} & y_{01} & 0 \\
# 0 & 1 & x_{01} & 0 & x_{01} & y_{01} \\
# 1 & 0 & -y_{02} & x_{02} & y_{02} & 0 \\
# 0 & 1 & x_{02} & 0 & x_{02} & y_{02} \\
# 1 & 0 & -y_{03} & x_{03} & y_{03} & 0 \\
# 0 & 1 & x_{03} & 0 & x_{03} & y_{03}
# \end{matrix}
# \right ]
# $$

# In[15]:


def build_m2(L1x,L1y, L2x, L2y, L3x, L3y):
    m2 = np.array([[1,0,-L1y, L1x, L1y, 0],[0,1,L1x, 0, L1x, L1y],[1,0,-L2y, L2x, L2y, 0],[0,1, L2x, 0, L2x, L2y],[1,0, -L3y, L3x, L3y,0],[0,1,L3x, 0, L3x, L3y]])
    return m2


# -  Step 6: Invert m2 to form m3
# 
# -  $ m3 =m2 ^{-1}$

# In[16]:


np.set_printoptions(suppress=True)
np.set_printoptions(linewidth=np.inf)


# In[17]:


def build_m3(m2):
    ## check for invertability
    if np.linalg.det(m2) != 0:
        m3 = np.linalg.inv(m2)
    return m3


# -  Step 7: create a column matrix m4 that contains the velocity data for the field sites
# 
# $$
# \left [
# \begin{matrix}
# Vx_1 \\
# Vy_1 \\
# Vx_2 \\
# Vy_2 \\
# Vx_3 \\
# Vy_3
# \end{matrix}
# \right ]
# $$

# In[18]:


def build_m4(L1dx, L1dy, L2dx, L2dy, L3dx, L3dy):
    m4=[[L1dx],[L1dy],[L2dx],[L2dy],[L3dx],[L3dy]]
    return m4


# -  Step 8: $m5 = m3 \cdot m4 $
# 
#   $m5 = 
#   \left [
#   \begin{matrix}
#   t_x \\
#   t_y \\
#   \Omega \\
#   \epsilon_{xx} \\
#   \epsilon_{yy} \\
#   \epsilon_{zz}
#   \end{matrix}
#   \right ]
#   $

# In[19]:


def build_m5(m3, m4):
    m5 = np.dot(m3,m4)
    return m5


# In[ ]:





# In[20]:


def output_translation_strain_values(m5):
    tx= m5[0][0]
    ty= m5[1][0]
    omega=m5[2][0]
    exx=m5[3][0]
    exy=m5[4][0]
    eyy=m5[5][0]
    
    trans_vel_vec=[tx, ty]
    trans_mag = np.sqrt(tx*tx+ty*ty)
    trans_vel_unit_vec=[tx/trans_mag,ty/trans_mag]
    azimuth1=np.arccos(np.dot(trans_vel_unit_vec, [[0],[1]]))
    azimuth1_deg=azimuth1*180/np.pi
    
    if tx <0:
        azimuth_t=2*np.pi - azimuth1
        azimuth_t_deg=360 - azimuth1_deg
    else:
        azimuth_t=azimuth1
        azimuth_t_deg=azimuth1_deg

    return [tx, ty, omega, exx, exy, eyy, trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t[0], azimuth_t_deg[0]]




# -  Step 10: Find the value of the rotation velocity $\Omega$ in $m5$
# 
# -  this is the rate at which the princial axes of strain are rotation relative to the original orientation of those lines. in radians $a^{-1}$
# 
# - negative means clockwise?

# In[21]:


# print('rotational strain rate (neg is clockwise) =', omega)


# -  Step 11: Define the 2D lagrangian strain rate tensor $\epsilon$, and lets name it m6
# 
#   $$\epsilon_{ij} = 
#   \left [
#   \begin{matrix}
#   \epsilon_{xx} & \epsilon_{xy} \\
#   \epsilon_{yx} & \epsilon_{yy}
#   \end{matrix}
#   \right ]
#   $$

# In[22]:


def strain_tensor(exx, exy, eyy):
    m6=np.array([[exx, exy],[exy,eyy]])
    return m6


# -  Step 12: Determine the orientations of the principal infinitesimal strain axes by finding the eigenvectors of the symmetrial Lagrangian strain tensor $\epsilon$
# 
# -  in 2D with an invertable matrix of linearly independent values, eigen values can be found with
# 
#   $\large\lambda_i = \large\frac {(\epsilon_{xx}+\epsilon_{yy}) \pm \sqrt{4\epsilon_{xy}\epsilon_{yx} + (\epsilon_{xx} - \epsilon_{yy}}^{2}}{2}$
# 
# -  and eigenvectors:
# 
#   $\det (\lambda \cdot I - A) = 0 $ where here, A = $\epsilon$
# 
# -  find the angle $\theta_2$ that coincides with the angle between the greatest principal strain axis and the north unit vector: name it $S_1$ (e1)
# 
# -  azimuth of $S_{2H}$ (e2) will be $90^{\circ}$ rotated from that

# In[23]:


def solve_principal_axes(m6):
    
    ## sort the eigen values and vectors
    if np.linalg.eig(m6)[0][0] >= np.linalg.eig(m6)[0][1]: 
        lambda1=np.linalg.eig(m6)[0][0]
        e1=np.linalg.eig(m6)[1][0]
        lambda2=np.linalg.eig(m6)[0][1]
        e2=np.linalg.eig(m6)[1][1]
    elif np.linalg.eig(m6)[0][0]<np.linalg.eig(m6)[0][1]:
        lambda1=np.linalg.eig(m6)[0][1]
        e1=np.linalg.eig(m6)[1][1]
        lambda2=np.linalg.eig(m6)[0][0]
        e2=np.linalg.eig(m6)[1][0]    
    
    ## now the angle between larger value eigen vector and unit north
    theta1=(np.arccos(np.dot([[0,1]], e1)))
    theta1_deg=(np.arccos(np.dot([[0,1]], e1)))*180/np.pi
    
    if e1[0] >0:
        azimuth_S1H=theta1
        azimuth_S1H_deg=theta1_deg
    else:
        azimuth_S1H=np.pi*2-theta1
        azimuth_S1H_deg=360-theta1_deg
    
    ## and the axis of minimal extension is orthogonal to that
    azimuth_S2H=azimuth_S1H+np.pi/2
    if azimuth_S2H > 2*np.pi:
        azimuth_S2H -= 2*np.pi
    azimuth_S2H_deg=azimuth_S1H_deg+90
    if azimuth_S2H > 360:
        azimuth_S2H -= 360

    return [lambda1, e1, lambda2, e2, azimuth_S1H[0], azimuth_S1H_deg[0], azimuth_S2H[0], azimuth_S2H_deg[0]]
# print('azimuth of axis of maximum extension (compass deg) = ', azimuth_S1H_deg[0])
# print('azimuth of axis of minimum extension (compass deg) = ', azimuth_S2H_deg[0])


# -  Step 13: Determinate the magnitude of the max shear strain $\gamma_{max}$ at $45^{\circ}$ to the max principal strain axis (e1):
# 
# 
# $ \gamma_{max} = \large 2\sqrt{\frac{\epsilon_{xx}-\epsilon_{yy}}{2}^2 + (\epsilon_{xy})^2} $
# 
# 
# note also that the difference between principal extensions is equal to the maximum shear strain. ($e_1, e_2$)

# In[24]:


def max_shear(exx, exy, eyy):
    max_shear_strain = 2*np.sqrt(((exx-eyy)/2)*((exx-eyy)/2) + exy*exy)
    return max_shear_strain
    # print('maximum shear strain = ' ,max_shear_strain)


# In[25]:


def flow_shear(exx, exy, eyy, vx, vy):
    flow_angle = np.atan(vy/vx)
    elon=exx*np.cos(flow_angle)**2+eyy*np.sin(flow_angle)**2+exy*np.sin(2*flow_angle)
    etrans=exx*np.sin(flow_angle)**2+eyy*np.cos(flow_angle)**2-exy*np.sin(2*flow_angle)
    eshear=(1/2)*(eyy-exx)*np.sin(2*flow_angle)+exy*np.cos(2*flow_angle)

    return elon[0], etrans[0], eshear[0]


# -  Step 14: Determine the areal strain rate between the GPS sites
# 
# -  a unit circle located with hte triangle prior to deformation turns into an ellipse.
# 
# -  the change in area between the circle and the ellipse, divided by the area of the circle is that area strain
# 
# -  unit circle area: $\pi$, ellipse area = $\pi \cdot S_1 \cdot S_2 $
# 
# -  area strain = (ellipse area - circle area)/ circle area
# 
# -  area strain is also equal to the first invarient of the strain tensor. an invariant tensor is a combination of tensor componentats that does not chage with different corrdinate systesm, that is:
#                   volume strain = $e_1 + e_2 + e_3 = \epsilon_{xx} + \epsilon_{yy} + \epsilon_{zz}$
# 
#     

# In[26]:


## these should read different, not the eigen values? but the eigen vectors with +1 along the identity

def compute_areal_strain(lambda1, lambda2):
    S1=1+lambda1
    S2=1+lambda2
    
    area_strain=np.dot(S1,S2)-1
    
    return area_strain
# print('area strain = ',area_strain)



# -  Step 15: ID and compute the second and thrid invarients of the strain tensor.
# 
#   the 2nd invarient is given according to our prior mX matricies:
# 
#   $ \sqrt{m6_{11}^2 + m6_{22}^2 + 2m6_{12}^2} = \sqrt{e_1^2 + e_2^2} $
# 
# 
#   the 3rd invarient is the determinant of the strain tensor
# 
#   $\det(\epsilon)$

# In[27]:


def compute_strain_invariants(m6):
    # first invariant is the trace:
    first_inv = m6[0][0]+m6[1][1]
    # print('first invariant = ', first_inv)
    
    second_inv=np.sqrt(  (m6[0][0]*m6[0][0]+m6[1][1]*m6[1][1])+(2*m6[0][1]*m6[0][1]))
    #sec_inv=np.sqrt(lambda1*lambda1+lambda2*lambda2)
    # print('second invarient = ', sec_inv)
    
    third_inv=np.linalg.det(m6)
    # print('third invarient = ', third_inv)
    
    return [first_inv, second_inv, third_inv]


# -  Step 16: Compute the uncertainties
# 
# diagonal matrix whose values are $\frac{1}{\sigma_{ix}^2}$ and $\frac{1}{\sigma_{iy}^2}$
# 
# define $m8 = m2^T$
# 
# $ m9 = (m8 \cdot m7 \cdot m2)^-1 $
# 
# 

# In[28]:


def compute_uncertainties(L1xe, L1ye, L2xe, L2ye, L3xe, L3ye):

    m7=np.array([[1/((L1xe)*(L1xe)), 0,0,0,0,0],[0,1/((L1ye)*(L1ye)),0,0,0,0],[0,0,1/((L2xe)*(L2xe)),0,0,0],[0,0,0,1/((L2ye)*(L2ye)),0,0],[0,0,0,0,1/((L3xe)*(L3xe)),0],[0,0,0,0,0,1/((L3ye)*(L3ye))]])
    
    m8=np.transpose(m2)
    
    m9=np.linalg.inv(np.dot(np.dot(m8,m7),m2))


    return [np.sqrt(m9[0][0]), np.sqrt(m9[1][1]), np.sqrt(m9[2][2]), np.sqrt(m9[3][3]), np.sqrt(m9[4][4]), np.sqrt(m9[5][5]), m9]
#print(m9)

# print('east-west translation error = ', m9[0][0], 'm')
# print('north-south translation error =', m9[1][1], 'm')
# print('rotation error = ', m9[2][2], 'radians a-1')
# print('e_xx error = ', m9[3][3], 'yr-1')
# print('e_xy error = ', m9[4][4], 'yr-1')
# print('e_yy error = ', m9[5][5], 'yr-1')



# In[29]:


#     m7=np.array([[1/((L1xe)*(L1xe)), 0,0,0,0,0],[0,1/((L1ye)*(L1ye)),0,0,0,0],[0,0,1/((L2xe)*(L2xe)),0,0,0],[0,0,0,1/((L2ye)*(L2ye)),0,0],[0,0,0,0,1/((L3xe)*(L3xe)),0],[0,0,0,0,0,1/((L3ye)*(L3ye))]])
#     m8 = np.transpose(m2)
# print(m8)
#     m9= np.linalg.inv(np.dot(np.dot(m8,m7),m2))
#     np.sqrt(m9[0][0])


#   - Summary of items

# In[30]:


# def print_output(triangle):
#     ### create output: each of the key bits of data above, and also save a plot
#     data_out=pd.DataFrame({'centerx':[centerx_utm13s],'centery':[centery_utm13s], 'translational_x':[tx], 'translational_x_err':[trans_x_err], 'translational_y':[ty],'translational_y_err':[trans_y_err],'translational_azimuth':[azimuth_t], 'translational_azimuth_deg':[azimuth_t_deg],'translational_mag':[trans_mag], 'angular_vel':[omega], 'angular_vel_err':[rotation_err], 'e_xx':[exx], 'e_xx_err':[exx_err], 'e_xy':[exy], 'e_xy_err':[exy_err],'e_yy':[eyy], 'e_yy_err':[eyy_err], 'S1H_azimuth_n':[azimuth_S1H], 'S1H_azimuth_n_deg':[azimuth_S1H_deg],'eigenvalue1':[lambda1],'S2H_azimuth_n':[azimuth_S2H],'S2H_azimuth_n_deg':[azimuth_S2H_deg],'eigenvalue2':[lambda2],'max_shear':[max_shear_strain], 'area_strain':[area_strain], '1st_inv':[first_inv],'2nd_inv':[second_inv],'3rd_inv':[third_inv], 'elon':[elon],'etrans':[etrans],'eshear':[eshear]})
#     f_out=fr"C:\Cambridge\Antarctica_23-34\T2\processed_resurvey\cronin_strain\processed_{triangle[0]}_{triangle[1]}_{triangle[2]}.csv"
#     data_out.to_csv(f_out,index=False)
    ## plot will need true center point, translation vector, S1H and S2H, strain ellipse, azimuth for maximum shear strain. 

## save it all somewhere. 


# In[31]:


## initialize output dataframe:
data_out=pd.DataFrame(columns=['ID', 'centerx','centery', 'translational_x',  'translational_x_err', 'translational_y', 'translational_y_err', 'translational_azimuth', 'translational_azimuth_deg', 'translational_mag', 'angular_vel','angular_vel_err', 'e_xx', 'e_xx_err','e_xy',  'e_xy_err','e_yy', 'e_yy_err', 'S1H_azimuth', 'S1H_azimuth_deg', 'eigenvalue1', 'e1_U', 'e1_V', 'S2H_azimuth','S2H_azimuth_deg', 'eigenvalue2', 'e2_U', 'e2_V', 'max_shear', 'area_strain','1st_inv','2nd_inv', '3rd_inv', 'elon','etrans','eshear'])

def build_output(data_out, triangle):
    dat=pd.DataFrame({'ID':[fr"{triangle[0]}_{triangle[1]}_{triangle[2]}"],'centerx':[centerx_utm13s],'centery':[centery_utm13s], 'translational_x':[tx], 'translational_x_err':[trans_x_err], 'translational_y':[ty],'translational_y_err':[trans_y_err],'translational_azimuth':[azimuth_t], 'translational_azimuth_deg':[azimuth_t_deg],'translational_mag':[trans_mag], 'angular_vel':[omega], 'angular_vel_err':[rotation_err], 'e_xx':[exx], 'e_xx_err':[exx_err], 'e_xy':[exy], 'e_xy_err':[exy_err],'e_yy':[eyy], 'e_yy_err':[eyy_err], 'S1H_azimuth':[azimuth_S1H], 'S1H_azimuth_deg':[azimuth_S1H_deg],'eigenvalue1':[lambda1], 'e1_U':[e1[0]],'e1_V':[e1[1]],'S2H_azimuth':[azimuth_S2H],'S2H_azimuth_deg':[azimuth_S2H_deg],'eigenvalue2':[lambda2], 'e2_U':[e2[0]], 'e2_V':[e2[1]],'max_shear':[max_shear_strain], 'area_strain':[area_strain], '1st_inv':[first_inv],'2nd_inv':[second_inv],'3rd_inv':[third_inv], 'elon':[elon],'etrans':[etrans],'eshear':[eshear]})
    if data_out.empty:
        data_out=dat
    else:
        data_out = pd.concat([data_out,dat])
    return data_out


# In[32]:


def print_output(data_out):
    f_out=fr"./field_data/{fileout}"
    data_out.to_csv(f_out, index=False)


# In[33]:


### work flow

for i in tri:
    #print(f'Processing triangle {i}')
    station = load_data(i)
    [L1x, L1xe, L1dx, L1y, L1ye, L1dy, L2x, L2dx, L2xe, L2y, L2dy, L2ye, L3x, L3dx, L3xe, L3y, L3dy, L3ye] =set_values(station)
    [centerx, centery, centerx_utm13s, centery_utm13s, L1x, L1y, L2x, L2y, L3x, L3y] = define_center(L1x, L2x, L3x, L1y,L2y,L3y)
    ## build the positional matrix
    m1 = build_m1(L1x, L1y, L2x, L2y, L3x,L3y)
    ## initialize the relational matrix
    m2 = build_m2(L1x, L1y, L2x, L2y, L3x,L3y)
    ## invert the relational matrix
    m3 = build_m3(m2)
    ## build velcoty array
    m4 = build_m4(L1dx, L1dy, L2dx, L2dy, L3dx, L3dy)
    ## solve for translational vector, angular velocity and instantaneous strain values for lagrangian strain rate tensor
    m5 = build_m5(m3,m4)
    ## output values
    [tx, ty, omega, exx, exy, eyy, trans_vel_vec, trans_mag, trans_vel_unit_vec, azimuth_t, azimuth_t_deg] = output_translation_strain_values(m5)
    ## define lagrangian strain tensor
    m6 = strain_tensor(exx, exy, eyy)
    ## sovle eigen values and vectors to find principal axes of the strain ellipse
    [lambda1, e1, lambda2, e2, azimuth_S1H, azimuth_S1H_deg, azimuth_S2H, azimuth_S2H_deg] = solve_principal_axes(m6)
    ## return max shear strain at 45 degress to s1h
    max_shear_strain = max_shear(exx,exy,eyy)
    ##calcualte shear in flow direction
    elon, etrans, eshear = flow_shear(exx,exy,eyy,m5[0],m5[1])
    ## find areal strain
    area_strain = compute_areal_strain(lambda1, lambda2)
    # calculate the strain tensor invariants
    [first_inv, second_inv, third_inv] = compute_strain_invariants(m6)
    ## uncertanties
    [trans_x_err, trans_y_err, rotation_err, exx_err, exy_err, eyy_err, m9] = compute_uncertainties(L1xe, L1ye, L2xe, L2ye, L3xe, L3ye)
    ## output data
    data_out = build_output(data_out, i)

print_output(data_out.reset_index(drop=True))


# In[ ]:


data_out=data_out.reset_index(drop=True)
# pd.set_option('display.max_rows', None)
# data_out


# In[ ]:


for i in range(len(data_out)):
    # if data_out['eigenvalue1'][i]>data_out['eigenvalue2'][i]:
    #     print(i, data_out['eigenvalue1'][i]*np.array([data_out['e1_U'][i],data_out['e1_V'][i]]), data_out.eigenvalue1[i], np.linalg.norm(data_out['eigenvalue1'][i]*np.array([data_out['e1_U'][i],data_out['e1_V'][i]]))) 
    #     print(i, data_out['eigenvalue2'][i]*np.array([data_out['e2_U'][i],data_out['e2_V'][i]]), data_out.eigenvalue2[i], np.linalg.norm(data_out['eigenvalue2'][i]*np.array([data_out['e2_U'][i],data_out['e2_V'][i]])))
    # else:
    #     print('no', i)
    if np.linalg.norm(data_out['eigenvalue1'][i]*np.array([data_out['e1_U'][i],data_out['e1_V'][i]]))> np.linalg.norm(data_out['eigenvalue2'][i]*np.array([data_out['e2_U'][i],data_out['e2_V'][i]])):
        print(i, 'MAX axis larger')
    else:
        print(i, 'min axis larger')


# In[ ]:


vector=np.array([data_out['e2_U'][i],data_out['e2_V'][i]])
vector*data_out['eigenvalue2'][i]


# In[ ]:


print('centerpoint = (',centerx_utm13s,',', centery_utm13s,')')
print('(relative) translational vector = <',tx,'+/-',np.sqrt(m9[0][0]),',',ty,'+/-',np.sqrt(m9[1][1]),'>')
print('azimuth of (relative) translational vector (compass deg) = ', azimuth_t_deg, 'degrees')
print('magnitude of (relative) translational vector = ', trans_mag, 'm a-1')
print('instantaneous angular velocity (- is clockwise) = ', omega, '+/-', np.sqrt(m9[2][2]), 'radians a-1')


print('Lagrangian strain tensor = ')
print('e_xx = ', m6[0][0], '+/-', np.sqrt(m9[3][3]))
print('e_xy = ', m6[0][1], '+/-', np.sqrt(m9[4][4]))
print('e_yy = ', m6[1][1], '+/-', np.sqrt(m9[5][5]))


print('Azimuth of maximum extension (compass deg) = ', azimuth_S1H_deg)
print('Maximum extension rate = ', lambda1, 'a-1')
print('Azimuth of minimum extension (compass deg) = ', azimuth_S2H_deg)
print('Minimum extension rate = ', lambda2, 'a-1')
print('Maximum Shear strain at 45 degress to S1H = ', max_shear_strain, 'a-1')

print('Areal Strain (- -> constriction) = ', area_strain, 'a-1')

print('1st invariant of the strain tensor = ', first_inv, 'a-1')
print('2nd invariant of the strain tensor = ', second_inv, 'a-1')
print('3rd invariant of the strain tensor = ', third_inv, 'a-1')


# In[ ]:


import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

X= data_out['centerx']
Y= data_out['centery']
x,y = np.meshgrid(X,Y)
plt.figure()
plt.quiver(X, Y, (np.abs(data_out.eigenvalue2))**(1/4)*data_out.e2_U, (np.abs(data_out.eigenvalue2))**(1/4)*data_out.e2_V, color='b', scale=None, headlength=0, headaxislength=0)
plt.quiver(X,Y, (np.abs(data_out.eigenvalue1))**(1/4)*data_out.e1_U, (np.abs(data_out.eigenvalue1))**(1/4)*data_out.e1_V, color='r', scale=None, headlength=0, headaxislength=0)
plt.xlabel('Easting UTM13S')
plt.ylabel('Northing UTM13S')
plt.grid()
plt.title('principal strain rates on T2 field site')
# plt.colorbar(label='eigen value magnitude')
legend_patch = mpatches.Patch(color='b', label='axis of maximum extension')
legend_patch2 = mpatches.Patch(color='r', label='axis of minimum extension')
# Add the legend
plt.legend(handles=[legend_patch, legend_patch2], loc='upper left')
plt.axis('equal')
plt.show()


# In[ ]:


X= data_out['centerx']
Y= data_out['centery']
x,y = np.meshgrid(X,Y)
plt.figure()
plt.quiver(X, Y, data_out['translational_x'], data_out['translational_y'], color='b', scale=None)
# plt.quiver(X,Y, np.sqrt(np.abs(data_out.eigenvalue1))*data_out.e1_U, np.sqrt(np.abs(data_out.eigenvalue1))*data_out.e1_V, color='r', scale=None, headlength=0, headaxislength=0)
plt.xlabel('Easting UTM13S')
plt.ylabel('Northing UTM13S')
plt.grid()
plt.title('translational velocities of strain centers on T2 field site')
# plt.colorbar(label='eigen value magnitude')
legend_patch = mpatches.Patch(color='b', label='velocity')
# legend_patch2 = mpatches.Patch(color='r', label='axis of minimum extension')
# Add the legend
plt.legend(handles=[legend_patch], loc='upper left')
plt.axis('equal')
plt.show()


# In[ ]:


for i in [7,8]:
    
    station = load_data(tri[i])
    [L1x, L1xe, L1dx, L1y, L1ye, L1dy, L2x, L2dx, L2xe, L2y, L2dy, L2ye, L3x, L3dx, L3xe, L3y, L3dy, L3ye] =set_values(station)

    x=[L1x, L2x, L3x]
    y=[L1y, L2y, L3y]
    vx=[L1dx, L2dx, L3dx]
    vy=[L1dy, L2dy, L3dy]

    print(x,y)
    print(vx, vy)

    plt.figure(1)
    plt.quiver(x, y, vx, vy, scale=None, width=0.01,headlength=2, headaxislength=2)


    


# In[ ]:





# In[ ]:





# In[ ]:


eyy


# In[ ]:


m6


# In[ ]:


np.linalg.eig(m6)


# In[ ]:


tri[i]


# In[ ]:




