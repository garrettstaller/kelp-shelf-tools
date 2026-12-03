'''
SHAPE_EXTRACTOR.py SOURCE CODE
Current Version: December 1st, 2026
'''

print('Loading in Raster Data \n')
# Load in Data               ![

# Kelp Forest Raster
kelp_raster          = rasterio.open(file_path)
kelp, kelp_x, kelp_y = geotiff_to_lonlat(file_path,coords=False)

# Get Mask of Kelp Forests
kelp_mask = kelp.copy()  # Make copy so original is around for debugging

# get true value of the minimum biomass is opting for this
if min_bio=='min': min_bio = np.nanmin(kelp[kelp!=0])
kelp_mask[kelp_mask<min_bio]    = np.nan  # set lower than min values to nan
kelp_mask[~np.isnan(kelp_mask)] = 1       # all other biomasses are set to 1
kelp_mask[np.isnan(kelp_mask)]  = 0       # and zero for nans to create 0/1 mask

# NOTE: kelp mask rows go from X --> 0 in the S --> N direction, so we need to flip the array
# Therefore we flip kelp_mask about the x-axis to ensure row numbering is increasing from S-->N
if plotting and plot_coords: kelp_mask_latlon = kelp_mask  # Save non flipped one for lat and lon plot
kelp_mask = kelp_mask[::-1,:]
#                            !]

if plotting:
# Plot Data                  ![
  # simply show raster
  if not plot_coords:
    print('Plotting Raster Grid \n')
    fig, ax = plt.subplots(1,1)
    ax.set_aspect(kelp_x.shape[0]/kelp_y.shape[1])
    ax.pcolormesh(kelp_x, kelp_y, kelp_mask, cmap=cmocean.cm.algae)

  # plot with coordinates
  else:
    print('Plotting Raster Data in Lat/Lon \n')
    _, kelp_lon, kelp_lat = geotiff_to_lonlat(file_path,plot_coords)
    fig, ax = plt.subplots(1,1)
    ax.set_aspect(kelp_lon.shape[0]/kelp_lat.shape[1])
    ax.pcolormesh(kelp_lon, kelp_lat, kelp_mask_latlon, cmap=cmocean.cm.algae)

  plt.show(block=False)
#                            !]

print('Data Slice Step \n')
# Slice out Data             ![

# Take user inputs here:
if interactive:
  print('Make selection of bounds:')
  n=1
  while True:
    # run input function
    response = input(f"lower-left ROW,COL as (x,y): ") if n==1 else input(f"upper-right ROW,COL as (x,y): ")
    if len(response.split(','))==2:
      # check validity of response
      try:
        x,y = int(response.split(',')[0]), int(response.split(',')[1])
      except:
        print('please make sure inputs are floats...')
        continue
      if n==1:
        left_col,bottom_row = x,y
        n+=1
      elif n==2:
        right_col,upper_row = x,y
        break
    else: print('please provide two points, comma-seperated')

# Slice:
kelp_region = kelp_mask[bottom_row:upper_row,left_col:right_col]

# Add Halo of x-grd points to serve as a buffer
x_lims = np.where(kelp_region.T==1)[0]
y_lims = np.where(kelp_region==1)[0]
# get a one grid point halo around kelp forest
kelp_only = kelp_region[y_lims[0]-buffer:y_lims[-1]+buffer+1,  # add one to end indices due to zero-based indexing
                        x_lims[0]-buffer:x_lims[-1]+buffer+1]

#                            !]

total_name = f"{output_name}_shape.nc"
print(f"Saving as {total_name}")
# File Saving                ![

kelp_da = xr.DataArray(
                       kelp_region,
                       dims=('eta_rho','xi_rho'),
                       name='algae_mask',
                       attrs={
                              'minimum biomass': min_bio
                             }
                      )

# from data array make set
kelp_ds = xr.Dataset({'algae_mask': kelp_da})

# Global Attributes
kelp_ds.attrs['resolution']  = kelp_raster.res  # LANDSAT resolution for grid interpolation
kelp_ds.attrs['lower left']  = [left_col, bottom_row] # For future indexing on similar grids
kelp_ds.attrs['upper right'] = [right_col, upper_row] # that is, grids of the same projection/size
kelp_ds.attrs['raster crs']  = kelp_raster.crs.wkt

kelp_ds.to_netcdf(total_name)
#                            !]
