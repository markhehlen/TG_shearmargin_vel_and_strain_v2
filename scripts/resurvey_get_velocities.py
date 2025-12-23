#!/usr/bin/env python
# coding: utf-8

# In[1]:


import pandas as pd
import numpy as np


# In[2]:


file=r"./field_data/resurvey_gpstime_joined.csv"
fileout=r"./field_data/resurvey_gpstime_joined_corrected.csv"


# In[3]:


## Load up the file, make sure it's sorted and indexed correctly

db=pd.read_csv(file)
pd.set_option('display.max_columns', None, 'display.max_rows', None)

db= db.sort_values(by=['Name']).reset_index(drop=True)


# In[4]:


for i in range(len(db)):
    db.loc[i,"Code"]=str(i)


# In[5]:


## take a peak
db


# In[6]:


# ## get mean offset in y, x along the slow side for corrections below:
# y_hat = 0
# x_hat = 0
# slownodes= [10,31,52,73,94,105]
# for i in slownodes:
#     # print(db.final_Northing[i] - db.Northing[i], db.final_Easting[i] - db.Easting[i])
#     #print('node ', i, 'y disp ', db.final_Northing[i] - db.Northing[i], 'x disp ', db.final_Easting[i] - db.Easting[i])
#     y_hat += (db.final_Northing[i] - db.Northing[i])/(db.final_gps_time[i]-db.gps_time[i])
#     x_hat += (db.final_Easting[i] - db.Easting[i])/(db.final_gps_time[i]-db.gps_time[i])

# y_hat = y_hat/len(slownodes)
# x_hat = x_hat/len(slownodes)

# print(x_hat*3600*24*365.25, y_hat*3600*365.25*24)



# In[7]:


# ### correcting for the slow side netR9 offset

# tim1_t = 231.26  # hours the slow (TIM1) netR9 was running
# tim1_y = 0.286   # northing displacement of netR9
# tim1_x = -0.182  # easting displacement of netR9

# tim1_y_rate = (tim1_y/tim1_t)/3600
# tim1_x_rate = (tim1_x/tim1_t)/3600 ## meters per second

# print(tim1_x_rate, tim1_y_rate)
# print(tim1_x_rate*3600*24*365.25, tim1_y_rate*3600*24*365.25)


# In[8]:


# t_0=0
# for i in slownodes:
#     t_0+=(db.final_gps_time[i]-db.gps_time[i])



# # for i in range(len(db)):
# #     print((db.final_gps_time[i]-db.gps_time[i])*tim1_y_rate+(db.final_Northing[i] - db.Northing[i]),((db.final_gps_time[i]-db.gps_time[i])*tim1_x_rate+(db.final_Easting[i] - db.Easting[i])))


# In[9]:


## gather the gps time scaled TIM1 netR9 offsets for the grid, and lets get at it
## yeah the smarter idea with less interpolation is to take the itslive vx, vy at the base station coordinates

### --- annnual mosaics
### itslive 22: vx=-17.42900, vy = 20.85647
### itslive 23: vx=-27.65166, vy = 14.13963
### itslive 24: vx=--9.83871, vy = 30.47489

## weighted means for ALL time over the base station. 
itslive_base_vx =  -9.83871
itslive_base_vy =  30.47489



#### calcuated from error and time weighted average of concurrent measurements from image pairs dec 24-jan 15 2023-2024, reprojeted to utm
base=pd.read_csv("./field_data/base_station_calculated_mean_offset.csv")
itslive_base_vx= base['vx_mean'][0]
itslive_base_vy= base['vy_mean'][0]

### this yields a much larger vx (negative), but it is perhaps the most accurate data we have for concurrent measurements.


### remember to go re-run the cronin and alley strain stuff after this if it depends on the grid. 

for i in range(len(db)):
    n_corr = (db.final_gps_time[i]-db.gps_time[i])*itslive_base_vy/(365.25*24*3600)
    e_corr = (db.final_gps_time[i]-db.gps_time[i])*itslive_base_vx/(365.25*24*3600)
    
    print('node', i, n_corr, e_corr)

    db.loc[i, 'final_Northing'] += n_corr
    db.loc[i, 'final_Easting'] += e_corr


# In[10]:


# ## gather the gps time scaled TIM1 netR9 offsets for the grid, and lets get at it
# for i in range(len(db)):
#     n_corr = (db.final_gps_time[i]-db.gps_time[i])*tim1_y_rate + y_hat
#     e_corr = (db.final_gps_time[i]-db.gps_time[i])*tim1_x_rate + x_hat
    
#     # print('node', i, n_corr, e_corr)

#     db.loc[i, 'final_Northing'] += n_corr
#     db.loc[i, 'final_Easting'] += e_corr


# In[11]:


db.to_csv(fileout, index=False)


# In[ ]:




