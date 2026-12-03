
# --- Local NetCDF Functions --- #
# save_forest()              ![

def save_forest(output_name,algae_b2d):

  algae_zbot = np.zeros([ny,nx])
  algae_zbot[algae_b2d!=0] = h[algae_b2d!=0]  # depth for each grid cell with kelp
  algae_zbot_ds = xr.DataArray(algae_zbot, dims=('eta_rho','xi_rho'), name='algae_zbot')

  algae_b2d_ds = xr.DataArray(algae_b2d, dims=('eta_rho','xi_rho'), name='algae_b2d')

  kelp_ds = xr.merge([algae_b2d_ds,algae_zbot_ds])

  # add attributes
  kelp_ds.attrs['regime']  = 'N/A' if regime is None else regime
  kelp_ds.attrs['biomass'] = biomass
  kelp_ds.attrs['npatches']= npatches
  kelp_ds.attrs['xi_pos']  = i_indices
  kelp_ds.attrs['eta_pos'] = j_indices
  kelp_ds.attrs['areas']   = patch_area

  final_name = f"{output_name}_patches.nc"

  kelp_ds.to_netcdf(f'{final_name}')

#                            !]

# --- Interactive Functions --- #
if interactive:
  # make attribute list global and empty if interactive method is used
  npatches = 0  # specify to ensure below options are sufficient
  # Location - anchor points
  i_indices = []
  j_indices = [] 
  # Physical Area - units: sqaure kilometers
  patch_area = []

# grab_indices()             ![

selected = {}
def grab_indices(x,y):
  ix = int(round(x))
  iy = int(round(y))
  selected['ix'] = ix
  selected['iy'] = iy
  return ix, iy

#                            !]

# add_forest()               ![

def add_forest(event,
               algae_b2d):

  if event.inaxes == ax:

    # from action, get inputs to get nearest indices
    ix, iy = grab_indices(event.xdata, event.ydata)
    print(f'\n Adding Kelp Forest at: {ix}, {iy}')

    # put them into shape function
    mound,area,perimeter = upload_shape(ix,iy,algae_b2d)

    # add to plot
    mound_obj = pu.add_cons(ax,xind,yind,mound,limit=[0,1],ncontours=1,lw=1.0,cb='darkgreen')
    
    plt.show(block=False)

    user_inp = input("\n Press 'Y' to ADD patch \n 'N' to REMOVE \n 'wq' to ADD/EXIT \n 'q' to EXIT:  ")
    # add/save routines
    if ('Y' in user_inp) or ('wq' in user_inp):
      algae_b2d = mound
      # add to attr. lists
      npatches=1
      i_indices.append(ix), j_indices.append(iy), patch_area.append(area)
      if ('wq' in user_inp):
        if auto_save: save_forest(output_name,algae_b2d)
        plt.close()
    # remove/exit routines
    elif ('N' in user_inp) or ('q' in user_inp):
      mound_obj.remove()
      if (user_inp=='q'):
        if auto_save: save_forest(output_name)
        plt.close()

    plt.show(block=False)

#                            !]

# upload_shape()             ![

def upload_shape(xpos,ypos,
                 algae_b2d):

    # From the pregrd filepath, get dataset
    kelp_ds = nc.load(pregrd_path)

    # get data to map onto grid
    algae_mask = nc.read(kelp_ds,'algae_mask',slicing=[0,None,None,None],to_numpy=True,verbose=False)
    mask_dx,mask_dy = kelp_ds.attrs['resolution']

    # define common grid
#    kelp_x, kelp_y = x[xpos], y[ypos]
#    Xc = X - kelp_x
#    Yc = Y - kelp_y

    # interpolate onto common grid
    # a) get arrays for old shape
    ny_old, nx_old = algae_mask.shape
    #x_old = np.linspace(0, 1, nx_old)
    #y_old = np.linspace(0, 1, ny_old)
    # NEW - cell-center coordinates in meters
    x_old = (np.arange(nx_old) + 0.5) * mask_dx
    y_old = (np.arange(ny_old) + 0.5) * mask_dy

    # b) find new number of points to match physical distance given resolitions
    dx_new, dy_new = 1/dx, 1/dy  # convert to res. from pm and pn
    #nx_new = int(nx_old*mask_dx/(1/dx))
    #ny_new = int(ny_old*mask_dy/(1/dy))
    # NEW - Added rounding
    nx_new = int(round(nx_old * mask_dx / dx_new))
    ny_new = int(round(ny_old * mask_dy / dy_new))

    # c) define new arrays based on new nx and ny values from b)
    #x_new = np.linspace(0, 1, nx_new)
    #y_new = np.linspace(0, 1, ny_new)
    #xx, yy = np.meshgrid(x_new, y_new)
    x_new = (np.arange(nx_new) + 0.5) * dx_new
    y_new = (np.arange(ny_new) + 0.5) * dy_new
    yy, xx = np.meshgrid(y_new, x_new, indexing='ij')

    # d) interpolate on grid using scipy function
    #interp = RegularGridInterpolator((y_old, x_old), algae_mask, method='linear')
    #mask_large = interp((yy, xx))

    interp = RegularGridInterpolator((y_old, x_old), algae_mask.astype(float),
                                     method='linear',
                                     bounds_error=False, fill_value=0)
    mask_large = interp((yy, xx))

    # adjust from interpolation
    mask_large = (mask_large >= 0.5).astype(algae_mask.dtype)
    #mask_large[mask_large!=0]=1

    # apply rotation
    mask_large = rotate(
                        mask_large,
                        angle=angle,      # 7 for Hollister, X for Arroyo
                        reshape=False,    # keeps original (n0, n1) shape — critical
                        order=0,          # nearest-neighbor: preserves binary/categorical mask values
                        mode='constant',
                        cval=0            # fill exposed corners with 0 (no kelp)
                       )

    # get true coordinates of mask_large
    # NOTE: nx added to ypos due to trasnposed shape
    mask_y = np.linspace(y[ypos],y[ypos]+((nx_new+1)*(1/dx))/1e3,nx_new)
    mask_x = np.linspace(x[xpos],x[xpos]+((ny_new+1)*(1/dy))/1e3,ny_new)

    # check where we need to cut our data
    x_lims = np.where(mask_x<=(nx*(1/dx)/1e3))[0]
    y_lims = np.where(mask_y<=(ny*(1/dy)/1e3))[0]
    x_outs = np.where(mask_x>(nx*(1/dx))/1e3)[0]
    y_outs = np.where(mask_y>(ny*(1/dy))/1e3)[0]

    if (len(x_outs)!=0) and (len(y_outs)!=0):
      mask_residual = mask_large[x_outs[0]:x_outs[-1]+1,y_outs[0]:y_outs[-1]+1]
    elif (len(x_outs)==0) and (len(y_outs)!=0):
      mask_residual = mask_large[:,y_outs[0]:y_outs[-1]+1]
    elif (len(y_outs)==0) and (len(x_outs)!=0):
      mask_residual = mask_large[x_outs[0]:x_outs[-1]+1,:]
    else:
      mask_residual = np.array([0])
    
    if len(mask_residual[mask_residual!=0])!=0:
      print('Data is being lost! Place again...')

    mask_large = mask_large[x_lims[0]:x_lims[-1]+1,y_lims[0]:y_lims[-1]+1]
    # add biomass
    mask_large = mask_large*biomass

    mound = algae_b2d.copy()
    # NOTE: Transposed again
    mound[ypos:ypos+mask_large.shape[1],xpos:xpos+mask_large.shape[0]] = mask_large[:,::-1].T

    # area:
    area = len(mask_large[mask_large!=0])*(mask_dx*mask_dy)

    # return matrix perimeter mask
    perimeter = np.zeros(mask_large.shape)
    perimeter[:,0] = 1
    perimeter[:,-1] = 1
    perimeter[0,:] = 1
    perimeter[-1,:] = 1
    full_perimeter = np.zeros(mound.shape)
    full_perimeter[ypos:ypos+perimeter.shape[1],xpos:xpos+perimeter.shape[0]] = perimeter[:,:].T

    return mound,area,full_perimeter

#                            !]

# --- Set Up --- #
print('Setting Up Grid \n')
# Setup Grid                 ![

# Load Dataset
grd_ds = nc.load(grd_path,'grd')

# Read in Variables
mask_rho = nc.read(grd_ds,'mask_rho',slicing=[0,None,None,None],to_numpy=True)
h        = nc.read(grd_ds,'h',slicing=[0,None,None,None],to_numpy=True)
pm       = nc.read(grd_ds,'pm',to_numpy=True)
pn       = nc.read(grd_ds,'pn',to_numpy=True)
# compute resolutions
dx,dy = np.mean(pm),np.mean(pn)

# Get arrays to plot against in RHO POINTS
nx,ny = grd_ds.sizes['xi_rho'],grd_ds.sizes['eta_rho']
# done in phyiscal units [km]
x = np.arange(0,nx,1)/dx/1e3
y = np.arange(0,ny,1)/dy/1e3
[X,Y] = np.meshgrid(x,y)

#                            !]
if plotting or interactive:
# Setup Plot                 ![
  from mpl_toolkits.axes_grid1 import AxesGrid
  fig = plt.figure(figsize=(14,12))
  grid = AxesGrid(fig, 111,
                  nrows_ncols=(1,1),
                  axes_pad=0.75,
                  cbar_mode='single',
                  cbar_location='right',
                  cbar_pad=0.1,
                  cbar_size='5%'
                  )
  axes = [grid[i] for i in range(1)]
  ax = axes[0]
  
  # plot in index space
  xind = np.arange(0,nx,1)
  yind = np.arange(0,ny,1)
  
  # plot depths
  im = ax.pcolormesh(xind,yind,h) 
  pu.add_mask(ax,xind,yind,mask_rho)
  
  pu.add_cons(ax,xind,yind,h,limit=[10, 25, 50, 75, 100, 150, 200, 250],ncontours=10,clabels=True,cb='orange')
  
  pu.set_axes(ax,'Xi Rho', 'Eta Rho', title='MAG Grid Editor')
  pu.set_colorbar(im,ax,'h',h,
                  clab='Depth [m]',cmap='Blues',
                  cax = grid.cbar_axes[0])

#                            !]
  print('Plot Ready \n')

# Init algae_b2d variable
algae_b2d = np.zeros([ny,nx])

# --- Full Routine --- #

if interactive:
  print("\n To add a kelp forest, simply select location on provided grid. \n When done, simply enter 'q'. If auto_save is True, a NetCDF will be provided :)")
  fig.canvas.mpl_connect('button_press_event',
                          lambda event: add_forest(event,algae_b2d))
  plt.show()
else:
  print(f"Placing Kelp Forest at Xi_Rho = {anchor_x}, Eta_Rho = {anchor_y} ")
  # Place Kelp Forest based on anchor points
  algae_b2d,area,perimeter = upload_shape(anchor_x,anchor_y,algae_b2d)

  # Define Attributes for Saving
  patch_area = area
  npatches   = 1
  i_indices, j_indices = anchor_x, anchor_y
  
  # Plot data
  if plotting: 
    pu.add_cons(ax,xind,yind,algae_b2d,limit=[0,1],ncontours=1,lw=1.0,cb='darkgreen')
    pu.add_cons(ax,xind,yind,perimeter,limit=[0,1],ncontours=1,lw=.7,cb='maroon')
    plt.show(block=False)

  if auto_save: 
    print(f"Saved as {output_name}_patches.nc")
    save_forest(output_name,algae_b2d)

