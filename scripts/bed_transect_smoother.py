#!/usr/bin/env python
# coding: utf-8

# In[1]:


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import UnivariateSpline
import glob
import os




# In[1]:


f=glob.glob(r"./bed_data/*bed.txt")

t_len= [ 15000, 15000, 20000, 20000]

for i,file in enumerate(f):
    
    # Load Data
    data= pd.read_csv(f'{file}', names=['x','bed'], sep='\t')

    x = data.x
    y = data.bed
    
    spline = UnivariateSpline(x, y, s=1)

    # dense values for smooth fit
    x_dense = np.linspace(0, t_len[i], int(t_len[i]/120))
    y_dense = spline(x_dense)

    
    y_prime = spline.derivative(n=1)(x_dense)
    y_2prime =spline.derivative(n=2)(x_dense)

    filename=os.path.basename(file)
    name = filename[:2].capitalize()
    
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
    np.savetxt(f'./bed_data/{filename[:5]}_smooth.csv',xy, delimiter=',')

    ## robot help
    # Suppose you have:
    # x_dense = dense x values (1D array)
    # y_2prime = second derivative evaluated at x_dense
    
    # Find indices where second derivative changes sign
    sign_changes = np.where(np.diff(np.sign(y_2prime)))[0]
    
    # Estimate zero crossings by linear interpolation between points around sign change
    zero_crossings = []
    for idx in sign_changes:
        x0, x1 = x_dense[idx], x_dense[idx+1]
        y0, y1 = y_2prime[idx], y_2prime[idx+1]
        
        # Linear interpolation for zero crossing: x_zero = x0 - y0 * (x1 - x0) / (y1 - y0)
        x_zero = x0 - y0 * (x1 - x0) / (y1 - y0)
        zero_crossings.append(x_zero)
    
    print(f'{name} Second derivative zero crossings at x =')
    print(zero_crossings)
        




