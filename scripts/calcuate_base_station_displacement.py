#!/usr/bin/env python
# coding: utf-8

# In[2]:


import pandas as pd
import numpy as np

# --- load and parse the data ---
df = pd.read_csv("./itslive/itslive-data/LAT-76.5107--LON-103.4393.csv", parse_dates=["mid_date"])

# Keep rows only where velocity error < velocity magnitude for each component
df = df[
    (df["v_error [m/yr]"] <= df["v [m/yr]"].abs()) &
    (df["vx_error [m/yr]"] <= df["vx [m/yr]"].abs()) &
    (df["vy_error [m/yr]"] <= df["vy [m/yr]"].abs())
]

# outlier filter
for comp in ["vx [m/yr]", "vy [m/yr]"]:
    mu = df[comp].mean()
    sigma = df[comp].std()
    subset = df[np.abs(df[comp] - mu) <=2 * sigma]

    
# --- field deployment dates ---
start = pd.Timestamp("2023-12-24")
end   = pd.Timestamp("2024-01-15")

# --- slice the dataframe ---
mask = (subset["mid_date"] >= start) & (subset["mid_date"] <= end)
subset = subset.loc[mask]

# --- optional: view or save ---
subset = subset.sort_values(by='mid_date').reset_index(drop=True)
# subset.to_csv("itslive_pairs_Dec2023_Jan2024.csv", index=False)


# In[3]:


df


# In[3]:


## into UTM 13S
import pyproj


def reproject_velocities(df, lat_col="lat", lon_col="lon",
                                      vx_col="vx [m/yr]", vy_col="vy [m/yr]",
                                      vx_err_col="vx_error [m/yr]", vy_err_col="vy_error [m/yr]"):
    """
    Project vx, vy velocities from points at lat lon to epsg3031 meters, and then reproject into local utm reference:
      - y' points from the South Pole through the point (true north)
      - x' is orthogonal to y' (true easting)
    Also propagate errors assuming vx, vy are uncorrelated.

    Returns a copy of df with new columns:
      vx_prime, vy_prime, vx_prime_error, vy_prime_error, x, y (UTM S meters, locally.)
    """
    # copy df to avoid modifying in-place
    df = df.copy()
    
    # --- coordinate transformation ---
    wgs84 = pyproj.CRS("EPSG:4326")
    epsg3031 = pyproj.CRS("EPSG:3031")
    proj = pyproj.Transformer.from_crs(wgs84, epsg3031, always_xy=True)
    
    df["x"], df["y"] = proj.transform(df[lon_col].values, df[lat_col].values)
    
    # --- compute unit vectors for rotated frame ---
    vecs = df[["x", "y"]].values
    norms = np.linalg.norm(vecs, axis=1).reshape(-1,1)
    y_units = vecs / norms
    x_units = np.column_stack([y_units[:,1], -y_units[:,0]])  # 90° rotation clockwise
    
    # --- project velocities ---
    v = df[[vx_col, vy_col]].values
    vx_prime = np.sum(v * x_units, axis=1)
    vy_prime = np.sum(v * y_units, axis=1)
    
    # --- propagate errors ---
    vx_err = df[vx_err_col].values
    vy_err = df[vy_err_col].values
    vx_prime_err = np.sqrt((x_units[:,0]*vx_err)**2 + (x_units[:,1]*vy_err)**2)
    vy_prime_err = np.sqrt((y_units[:,0]*vx_err)**2 + (y_units[:,1]*vy_err)**2)
    
    # --- store results ---
    df["vx_prime"] = vx_prime
    df["vy_prime"] = vy_prime
    df["vx_prime_error"] = vx_prime_err
    df["vy_prime_error"] = vy_prime_err
    
    return df


# In[4]:


subset = reproject_velocities(subset)


# In[5]:


# --- weighted mean and std calculation ---
def weighted_stats(values, errors):
    #Return weighted mean and standard deviation given values and 1\sigma errors
    weights = 1 / np.square(errors)
    wmean = np.sum(weights * values) / np.sum(weights)
    # Weighted sample variance
    variance = np.sum(weights * (values - wmean)**2) / np.sum(weights)
    wstd = np.sqrt(variance)
    return wmean, wstd

vx_mean, vx_std = weighted_stats(subset["vx_prime"], subset["vx_prime_error"])
vy_mean, vy_std = weighted_stats(subset["vy_prime"], subset["vy_prime_error"])

print(f"Weighted mean vx: {vx_mean:.2f} ± {vx_std:.2f} m/yr")
print(f"Weighted mean vy: {vy_mean:.2f} ± {vy_std:.2f} m/yr")


# In[6]:


## if we want to include date_dt as longer = more reliable
# --- weighted mean and std calculation with date_dt weighting ---
def weighted_stats_time(values, errors, dt_days):
    """
    Return weighted mean and standard deviation given values, 1σ errors,
    and a weighting factor proportional to the duration (dt_days).
    """
    # combined weight: longer dt gets more weight, smaller error gets more weight
    weights = dt_days / np.square(errors)
    
    # weighted mean
    wmean = np.sum(weights * values) / np.sum(weights)
    
    # weighted sample variance (unbiased)
    variance = np.sum(weights * (values - wmean)**2) / np.sum(weights)
    wstd = np.sqrt(variance)
    
    return wmean, wstd

# --- compute weighted mean/std for rotated velocities ---
vx_mean, vx_std = weighted_stats_time(
    subset["vx_prime"].values,
    subset["vx_prime_error"].values,
    subset["date_dt [days]"].values
)

vy_mean, vy_std = weighted_stats_time(
    subset["vy_prime"].values,
    subset["vy_prime_error"].values,
    subset["date_dt [days]"].values
)

print(f"Weighted mean vx': {vx_mean:.2f} ± {vx_std:.2f} m/yr")
print(f"Weighted mean vy': {vy_mean:.2f} ± {vy_std:.2f} m/yr")


# In[7]:


#lets compare that to the unfiltered wild data

df_utm = reproject_velocities(df)

# # --- define your date range ---
# start = pd.Timestamp("2023-12-24")
# end   = pd.Timestamp("2024-12-23")

# # --- slice the dataframe ---
# mask = (df_utm["mid_date"] >= start) & (df_utm["mid_date"] <= end)
# df_utm = df_utm.loc[mask]

# --- define your date range ---
start = pd.Timestamp("2023-12-24")
end   = pd.Timestamp("2024-01-15")

# --- slice the dataframe ---
mask = (df_utm["mid_date"] >= start) & (df_utm["mid_date"] <= end)
df_utm = df_utm.loc[mask]

vx_mean, vx_std = weighted_stats_time(
    df_utm["vx_prime"].values,
    df_utm["vx_prime_error"].values,
    df_utm["date_dt [days]"].values
)

vy_mean, vy_std = weighted_stats_time(
    df_utm["vy_prime"].values,
    df_utm["vy_prime_error"].values,
    df_utm["date_dt [days]"].values
)

print(f"Weighted mean vx': {vx_mean:.3f} ± {vx_std:.3f} m/yr")
print(f"Weighted mean vy': {vy_mean:.3f} ± {vy_std:.3f} m/yr")


# In[8]:


# Create a summary DataFrame
summary_df = pd.DataFrame([{
    "vx_mean": vx_mean,
    "vx_std": vx_std,
    "vy_mean": vy_mean,
    "vy_std": vy_std
}])

# Optional: save to CSV
summary_df.to_csv("./field_data/base_station_calculated_mean_offset.csv", index=False)




