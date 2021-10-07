I define the function as below.

```python
def interpolate_value(dat,z,elev,lat,lon):
    """
    interpolate value 
    
    Parameters
    ----------
    dat : np.ndarray
        value (example : 36x64x128)
    z : np.ndarray
        height (example : 36x64x128)
    elev : float
        elevation
    lat : float 
        latitude
    longtitude
        longtitude
        
    Returns
    ----------
    val : float
        interpolated value
    """
    def xylayer(lon,lat):
        """
        find lat and lon parameter from gtool (128x64)

        Parameter
        ---------
        lon : float
            longititude
        lat : float
            latitude

        Returns
        ----------
        0. max_lon : float
            max longtitude
        1. min_lon : float
            min longtitude
        2. max_lat : float
            max latitude
        3. min_lat : float
            min latitude
        4. mxln : int
            max longtitude index
        5. mxln : int
            min longtitude index
        6. mxlt : int
            max latitude index
        7. mnlt : int
            min latitude index
        """
        grid=pygtool.readgrid();xx,yy=grid.getmesh(cyclic=True)
        lng = xx[0,:] - 180
        lt = yy[:,0]

        for ix in range(len(lng)-1):
            if lng[ix] < lon and lng[ix+1] > lon:
                max_lon = lng[ix];min_lon = lng[ix+1]
        for ix in range(len(lt)-1):
            if lt[ix] > lat and lt[ix+1] < lat:
                max_lat = lt[ix];min_lat = lt[ix+1]
        if lt[ix+1]>lat: # over max latitude
            max_lat = lat
            min_lat = lat
            

        for i,j in enumerate(lng):
            if j == max_lon:
                mxln = i 
            if j == min_lon:
                mnln = i 
        for i,j in enumerate(lt):
            if j == max_lat:
                mxlt = i 
            if j == min_lat:
                mnlt = i 
        if max_lat == min_lat:
            mxlt = 63
            mnlt = 63
        return max_lon,min_lon,max_lat,min_lat,mxln,mnln,mxlt,mnlt

    
    xyLayer = xylayer(lon,lat)
    mxlon = xyLayer[0];mnlon = xyLayer[1];mxlat = xyLayer[2];mnlat = xyLayer[3]
    mxlon_inx = xyLayer[4];mnlon_inx = xyLayer[5];mxlat_inx = xyLayer[6];mnlat_inx = xyLayer[7]
    Re = 6.37*1e6
    Rq = Re * math.sin(math.radians(lat))
    if mxlat != mnlat :
        mxmn = np.pi * Rq ** 2 * abs(mxlat - mnlat)/360
        mxs  = np.pi * Rq ** 2 * abs(mxlat - lat)/360
        mns  = np.pi * Rq ** 2 * abs(lat - mnlat)/360
        q = mns/mxmn ; invq = mxs/mxmn
    else:
        q = 1;invq = 0

    Rp=Re*math.cos(math.radians(mxlat))
    mxmn = np.pi * Rp ** 2 * abs(mxlon - mnlon)/360
    mxs  = np.pi * Rp ** 2 * abs(mxlon - lon)/360
    mns  = np.pi * Rp ** 2 * abs(lon - mnlon)/360
    p = mns/mxmn ; invp = mxs/mxmn

    Rs=Re*math.cos(math.radians(mnlat))
    mxmn = np.pi * Rs ** 2 * abs(mxlon - mnlon)/360
    mxs  = np.pi * Rs ** 2 * abs(mxlon - lon)/360
    mns  = np.pi * Rs ** 2 * abs(lon - mnlon)/360
    s = mns/mxmn ; invs = mxs/mxmn
    
    for hinx in range(35):
        m_n_z   = z[hinx,mnlat_inx,mnlon_inx];m1_n_z  = z[hinx,mnlat_inx,mxlon_inx]
        m_n1_z  = z[hinx,mxlat_inx,mnlon_inx];m1_n1_z = z[hinx,mxlat_inx,mxlon_inx]
        height = invq * (invs * m_n_z + s * m1_n_z) + q * (invp * m_n1_z + p * m1_n1_z)

        m_n_z_p1   = z[hinx+1,mnlat_inx,mnlon_inx];m1_n_z_p1  = z[hinx+1,mnlat_inx,mxlon_inx]
        m_n1_z_p1  = z[hinx+1,mxlat_inx,mnlon_inx];m1_n1_z_p1 = z[hinx+1,mxlat_inx,mxlon_inx]    
        height_p1 = invq * (invs * m_n_z_p1 + s * m1_n_z_p1) + q * (invp * m_n1_z_p1 + p * m1_n1_z_p1)

        if height > elev:
            break
        if height < elev and  height_p1 > elev:
            break

    mxmnz = height_p1 - height;mxz = height_p1 - elev;mnz = elev - height
    
    mndat = dat[hinx,mnlat_inx,mnlon_inx];m1ndat = dat[hinx,mnlat_inx,mxlon_inx]
    mn1dat = dat[hinx,mxlat_inx,mnlon_inx];m1n1dat = dat[hinx,mxlat_inx,mxlon_inx]

    zdat = invq * (invs * mndat + s * m1ndat) + q * (invp * mn1dat + p * m1n1dat)
    if hinx > 0:
        mndat = dat[hinx+1,mnlat_inx,mnlon_inx];m1ndat = dat[hinx+1,mnlat_inx,mxlon_inx]
        mn1dat = dat[hinx+1,mxlat_inx,mnlon_inx];m1n1dat = dat[hinx+1,mxlat_inx,mxlon_inx]
        z1dat = invq * (invs * mndat + s * m1ndat) + q * (invp * mn1dat + p * m1n1dat) 

        val = zdat * (mxz/mxmnz) + z1dat * (mnz/mxmnz)
    else:
        val = zdat
    return val
```
Set up for using above function.
(pygtool is [this OSS](https://github.com/earth06/pygtool3))

```python
# import library
import pywdcgg
import pygtool

# set year and month
yr = 2001
mn = 1

# set ch4 and z file
dat = pygtool.read3d("ch4".format(str(yr)),count=mn)
dat = dat.getarr(timestep=mn-1)
z   = pygtool.read3d("z".format(str(yr)),count=mn)
z   = z.getarr(timestep=mn-1)

# read WDCGG file using pywdcgg
rdat = pw.read_file("/mnt/dg1/nakata/WDCGG/ch4/data/site/MLO/monthly/ch4_mlo_surface-insitu_2_3001-9999_monthly.txt")
ainfo = rdat.about_info()
lat  = float(ainfo["latitude"])
lon  = float(ainfo["longitude"])
elev = float(ainfo["elevation"])

# interpolated value
interpolate_value(dat,z,elev,lat,lon)
```

# algorithm
![image](https://user-images.githubusercontent.com/43740221/136345966-342f7975-dd97-468e-836c-ce693c237694.png)

First define the point to be interpolated as ☆ and the four surrounding points as

<a href="https://www.codecogs.com/eqnedit.php?latex=f(m,n),&space;f(m&plus;1,n),&space;f(m,n&plus;1),f(m&plus;1,n&plus;1)" target="_blank"><img src="https://latex.codecogs.com/gif.latex?f(m,n),&space;f(m&plus;1,n),&space;f(m,n&plus;1),f(m&plus;1,n&plus;1)" title="f(m,n), f(m+1,n), f(m,n+1),f(m+1,n+1)" /></a>

The endpoints between each point are defined as _**p**_, _**1-p**_, _**q**_, _**1-q**_, _**r**_, _**1-r**_.

From the above, the point ☆ to be complemented can be obtained as

**<a href="https://www.codecogs.com/eqnedit.php?latex=q((1-p)f(m,n&plus;1)&space;&plus;&space;pf(m&plus;1,n&plus;1))&space;&plus;&space;(1-q)({(1-s)f(m,n)&space;&plus;&space;sf(m&plus;1,n)})" target="_blank"><img src="https://latex.codecogs.com/gif.latex?q((1-p)f(m,n&plus;1)&space;&plus;&space;pf(m&plus;1,n&plus;1))&space;&plus;&space;(1-q)({(1-s)f(m,n)&space;&plus;&space;sf(m&plus;1,n)})" title="q((1-p)f(m,n+1) + pf(m+1,n+1)) + (1-q)({(1-s)f(m,n) + sf(m+1,n)})" /></a>**

※ If the latitude defined by xx,yy is exceeded, the maximum value is used

![image](https://user-images.githubusercontent.com/43740221/136345918-a1b86dbd-7d6f-4f36-871b-537f526ba4bd.png)