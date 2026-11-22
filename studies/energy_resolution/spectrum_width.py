"""Direct Scott-KDE widths and fine-grid bootstrap for independent trajectories."""
import math

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq, minimize_scalar
from scipy.signal import find_peaks
from scipy.stats import gaussian_kde


def ratio(peak, lo, hi):
    return 100 * (hi-lo)/peak

def exact_width(x, factor=1.0):
    kde = gaussian_kde(x, bw_method=len(x)**(-.2)*factor)
    bw = float(np.sqrt(kde.covariance[0,0]))
    grid = np.linspace(x.min()-7*bw, x.max()+7*bw, 2049)
    y = kde(grid)
    peaks = find_peaks(y)[0]
    p = int(y.argmax())
    def density(t): return float(kde([t])[0])
    peak = minimize_scalar(lambda z: -density(z), bounds=(grid[p-1],grid[p+1]),method="bounded").x
    half = density(peak)/2
    edges = np.flatnonzero((y[:-1]>=half)!=(y[1:]>=half))
    roots = [brentq(lambda z:density(z)-half,grid[k],grid[k+1]) for k in edges]
    out = dict(peak_keV=peak, bandwidth_keV=bw, modes_keV=grid[peaks].tolist(),
               relative_heights=(y[peaks]/density(peak)).tolist(), half_crossings_keV=roots)
    out["dominant_R_pct"] = ratio(peak,*roots) if len(roots)==2 else None
    out["R_pct"] = out["dominant_R_pct"] if len(peaks)==1 else None
    return out

class BinnedSpectrum:
    """Linear binning to speed up repeated Gaussian KDEs on a fixed fine grid."""
    def __init__(self,x):
        self.x=x
        sigma=x.std(ddof=1)
        self.grid=np.linspace(x.min()-4*sigma,x.max()+4*sigma,1537)
        self.dx=self.grid[1]-self.grid[0]
        t=(x-self.grid[0])/self.dx
        self.k=t.astype(int)
        self.frac=t-self.k

    def evaluate(self,counts):
        y=np.bincount(self.k,weights=counts*(1-self.frac),minlength=len(self.grid))
        y+=np.bincount(self.k+1,weights=counts*self.frac,minlength=len(self.grid))
        mu=np.average(self.x,weights=counts)
        sd=math.sqrt(np.dot(counts,(self.x-mu)**2)/(len(self.x)-1))
        y=gaussian_filter1d(y,sd*len(self.x)**(-.2)/self.dx,mode="constant",truncate=7)
        p=int(y.argmax()); half=y[p]/2
        edge=np.flatnonzero((y[:-1]>=half)!=(y[1:]>=half))
        modes=find_peaks(y)[0]
        if len(edge)!=2:
            return np.nan,len(modes)
        crossings=self.grid[edge]+(half-y[edge])*self.dx/(y[edge+1]-y[edge])
        offset=.5*(y[p-1]-y[p+1])/(y[p-1]-2*y[p]+y[p+1])
        return ratio(self.grid[p]+offset*self.dx,*crossings),len(modes)
