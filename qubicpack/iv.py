"""
$Id: iv.py

$auth: Steve Torchinsky <satorchi@apc.in2p3.fr>
$created: Wed 05 Jul 2017 14:39:42 CEST
$license: GPLv3 or later, see https://www.gnu.org/licenses/gpl-3.0.txt

          This is free software: you are free to change and
          redistribute it.  There is NO WARRANTY, to the extent
          permitted by law.

methods to plot and analyse I-V curves

"""
import numpy as np
import sys,os,time
from copy import copy
import datetime as dt
import matplotlib.pyplot as plt
from glob import glob
import pickle
from scipy.optimize import curve_fit
from satorchipy.utilities import make_errmsg

from .utilities import TES_index, figure_window_title
from .pix2tes import assign_pix2tes,pix2tes,tes2pix
from .plot_fp import plot_fp

def exist_iv_data(self):
    '''
    check if we have I-V data
    '''
    if not self.exist_timeline_data():
        self.printmsg('No Data!',verbosity=2)
        return False

    epsilon = np.abs(self.max_bias - self.min_bias)
    if epsilon < 0.01:
        self.printmsg('Stable bias:  No I-V data!')
        return False

    biasphase = self.determine_bias_modulation()
    if 'iperiod' not in biasphase.keys():
        self.printmsg('Insufficient data for I-V: No iperiod on biasphase',verbosity=1)
        return False
    
    if biasphase['iperiod']<1:
        self.printmsg('Insufficient data:  No I-V data! iperiod=%s' % iperiod)
        return False

    #### LEGACY: if we want to use data from 2017/2018 ##########################################################
    # try to convert timeline data to I-V data
    # if not isinstance(self.adu,np.ndarray):
    #     self.timeline2adu()        
    # if not isinstance(self.adu,np.ndarray):
    #     self.printmsg('No I-V data!',verbosity=2)
    #     return False
    # if self.vbias.shape[0]!=self.adu.shape[1]:
    #     self.printmsg("I and V don't match! npts V = %i, npts I = %i" % (self.vbias.shape[0],self.adu.shape[1]))
    #     return False
    ##############################################################################################################



    ####### extra testing, probably unnecessary ##########
    # self.assign_physical_units(use_iv_filter=False)
    # if not isinstance(self.timeline_vbias,np.ndarray):
    #     self.printmsg('No bias data!',verbosity=2)
    #     return False

    # if self.timeline_vbias.shape[0]!=self.timeline_array().shape[1]:
    #     self.printmsg("I and V don't match! npts V = %i, npts I = %i" % (self.vbias.shape[0],self.adu.shape[1]))
    #     return False
    
    return True

def wait_a_bit(self,pausetime=None):
    if pausetime is None:
        pausetime=self.pausetime
    else:
        self.assign_pausetime(pausetime)
        
    print("waiting %.3f seconds" % pausetime)
    time.sleep(pausetime)
    return

def lut(self,v,vmin=3.0,vmax=9.0):
    '''
    a colour look up table for showing Vturnover in the I-V plots
    '''
    vfractional=(v-vmin)/(vmax-vmin)
    colourmap = plt.cm.get_cmap('Spectral_r')
    rgb=colourmap(vfractional)
    return rgb

def n_masked(self):
    '''
    find the number of masked samples per integration
    '''
    if self.rawmask is None:
        rawmask_added_date=dt.datetime.strptime('2018-02-14 11:30','%Y-%m-%d %H:%M')
        if self.obsdate < rawmask_added_date: return 8
        return 0

    n_masked=0
    for val in self.rawmask:
        for idx in range(8):
            masked = val & 1
            n_masked+=masked
            val = val >> 1
    return n_masked
        
def setup_plot_Vavg(self,axes=None):
    ttl = str('Average Current per TES with different Vbias')
    plt.ion()
    fig = plt.figure()
    figure_window_title(fig,ttl)
    fig.suptitle(ttl,fontsize=16)
    if isinstance(axes,list) or isinstance(axes,np.ndarray): plt.axis(axes)
    plt.xlabel('TES number')
    plt.ylabel('I  /  $\\mu$A')
    return fig

def plot_Vavg(self,Vavg,Vbias,offset=None,axes=None):
    Iavg=self.ADU2I(Vavg,offset)
    
    lbl=str('V$_{bias}$ = %.2fV' % Vbias)
    plt.cla()
    if isinstance(axes,list) or isinstance(axes,np.ndarray): plt.axis(axes)
    plt.xlabel('TES number')
    plt.ylabel('I  /  $\\mu$A')
    # plot markers with no lines
    plt.plot(Iavg,marker='D',drawstyle='steps-mid',linestyle='none',color='green',label=lbl)
    # plot bars up to the markers
    tes_axis=np.arange(self.NPIXELS)-0.25
    plt.bar(tes_axis,height=Iavg,color='pink',width=0.5)
    plt.legend()
    plt.pause(0.01)
    return

def plot_iv_all(self,selection=None,xwin=True):
    if isinstance(self.vbias,np.ndarray):
        vbias = self.vbias
    else:
        vbias = self.timeline_vbias
    
    ttl=str('QUBIC I-V curves (%s)' % (self.obsdate.strftime('%Y-%b-%d %H:%M UTC')))
    if isinstance(selection,list):
        nselection=0
        for val in selection:
            if val: nselection+=1
    else:
        nselection=self.NPIXELS
                
    subttl=str('plotting curves for %i TES out of %i' % (nselection,self.NPIXELS))
    if xwin: plt.ion()
    else: plt.ioff()
    fig=plt.figure()
    if xwin: figure_window_title(fig,ttl)
    fig.suptitle(ttl+'\n'+subttl,fontsize=16)
    plt.xlabel('TES Voltage  /  V')
    plt.ylabel('Current  /  $\\mu$A')

    offset=[]
    colour_idx=0
    ncolours=len(self.colours)
    for TES_idx in range(self.NPIXELS):
        TES=TES_idx+1

        if (not isinstance(selection,list)) or (selection[TES_idx]):
            istart,iend = self.selected_iv_curve(TES)
            Ites = self.Ites(TES)[istart:iend]
            bias = vbias[istart:iend]
            if colour_idx >= ncolours:colour_idx = 0
            plt.plot(bias,Ites,color=self.colours[colour_idx])
            colour_idx += 1

    pngname = 'TES_IV_array-%s_ASIC%i_all_%s.png' % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    plt.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    return fig

def setup_plot_iv_multi(self,nrows=16,ncols=8,xwin=True):
    ttl = str('QUBIC I-V curves (%s)' % (self.obsdate.strftime('%Y-%b-%d %H:%M UTC')))

    nbad = 0
    for val in self.is_good_iv():
        if not val: nbad += 1
    ttl += str('\n%i flagged as bad pixels' % nbad)
    
    if xwin: plt.ion()
    else: plt.ioff()
    fig,axes = plt.subplots(nrows,ncols,sharex=True,sharey=False)
    if xwin: figure_window_title(fig,ttl)
    fig.suptitle(ttl,fontsize=16)
    plt.xlabel('TES Voltage  /  V')
    plt.ylabel('Current  /  $\\mu$A')
    return fig,axes

def plot_iv_multi(self, xwin=True):
    '''
    plot all TES I-V curves on a grid
    the optional list "is_good" is boolean for each TES
    if present, a label will be shown on each curve indicating 
    whether that TES is considered good or not
    '''
    if not self.exist_iv_data():return None
    retval = {}
    ngood = self.ngood()
    nrows = 16
    ncols = 8
    fig,axes = self.setup_plot_iv_multi(nrows,ncols,xwin)
    retval['fig'] = fig
    
    TES_idx = 0
    for row in range(nrows):
        for col in range(ncols):
            TES = TES_idx+1
            
            axes[row,col].get_xaxis().set_visible(False)
            axes[row,col].get_yaxis().set_visible(False)

            istart,iend = self.selected_iv_curve(TES)
            Ites = self.Ites(TES)[istart:iend]
            Vtes = self.Vtes(TES)[istart:iend]
            self.draw_iv(Ites,Vtes,colour='blue',axis=axes[row,col])
            text_x = max(Vtes)
            text_y = min(Ites)
            axes[row,col].text(text_x,text_y,str('%i' % (TES_idx+1)),va='bottom',ha='right',color='black')

            if (not self.is_good_iv() is None)\
               and (not self.is_good_iv()[TES_idx]):
                axes[row,col].set_facecolor('red')

            TES_idx+=1

    pngname = 'TES_IV_array-%s_ASIC%i_thumbnail_%s.png' % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    retval['pngname'] = pngname
    plt.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    
    return retval

def plot_iv_focalplane(self,xwin=True):
    '''
    plot the I-V curves in thumbnails mapped to the physical location of each detector
    '''
    if not self.exist_iv_data():return None

    args= {}
    key = 'ASIC%i' % self.asic
    
    args['title'] = 'QUBIC Focal Plane I-V curves: %s' % self.obsdate.strftime('%Y-%b-%d %H:%M UTC')
    subttl_list = []
    subttl_list.append(self.infotext())
    args['obsdate'] = self.obsdate

    Vtes,adu = self.best_iv_curve()
    args[key] = adu

    keyx = '%s x-axis' % key
    args[keyx] = Vtes

    keygood = '%s good' % key
    args[keygood] = self.is_good_iv()

    keybg = '%s bg' % key
    args[keybg] = self.turnover()

    ngood = self.ngood()
    if ngood is not None:
        subttl_list.append('%i flagged as bad pixels : yield = %.1f%%' %
                           (self.NPIXELS-ngood,100.0*ngood/self.NPIXELS))
    args['subtitle'] = '\n'.join(subttl_list)
    
    pngname = 'TES_IV_array-%s_ASIC%i_%s.png' % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    args['pngname'] = pngname

    plot_fp(args)
    return args



def make_line(self,pt1,pt2,xmin,xmax):
    '''
    make a line with extents xmin,xmax which includes the two points pt1, and pt2
    y=mx+b
    '''
    m = (pt2[1]-pt1[1]) / (pt2[0]-pt1[0])
    b = pt1[1] - (m*pt1[0])

    ymin=m*xmin+b
    ymax=m*xmax+b
    print('straight line should go through the origin: b=%.5e =  0?' % b)
    return [ymin,ymax]

def draw_tangent(self,TES):
    '''
    make a tangent line of the I-V curve fit at the maximum Vtes with the slope of "R1"
    '''
    filterinfo = self.filterinfo(TES)
    if filterinfo is None: return None,None
    if 'fit' not in filterinfo.keys(): return None,None
    fitinfo = filterinfo['fit']
        
    R1 = self.R1(TES)
    if R1 is None: return None,None
    # tangent is determined by the fit
    slope = 1/R1

    # use the selected curve end points
    istart = fitinfo['istart'] + fitinfo['npts_curve']*fitinfo['curve index']
    iend = istart + fitinfo['npts_curve']
    imax = np.argmax(self.Vtes(TES)[istart:iend])
    
    Iend = self.Ites(TES)[istart+imax]
    Vend = self.Vtes(TES)[istart+imax]
                    
    Iinfinity = self.Vinfinity
    # The line is described by: y = slope*x + I0 + offset
    #I0 = Iinfinity - slope*self.Vinfinity - offset
    
    # The line is described by: I = slope*V + I0
    I0 = Iend - slope*Vend

    xpts = [0.0,Vend]
    ypts = [I0,Iend]
    plt.plot(xpts,ypts,linestyle='dashed',color='green',label='model normal region')
    retval = {'I0':I0, 'Iend':Iend, 'Vend':Vend}
    return retval

def fitted_iv_curve(self,TES, Vtes=None):
    '''
    make a curve from the fit parameters
    default behaviour: return a curve over the range of Vtes
    if Vtes is given, compute the model at that point
    '''
    filterinfo = self.filterinfo(TES)
    if filterinfo is None:return None

    fit = filterinfo['fit']

    # LEGACY: this is required for the "mixed" and "combined" models
    # self.TES = TES 
    TESidx = TES - 1

    if Vtes is None:
        istart,iend = self.selected_iv_curve(TES)
        Vtes = self.timeline_Vtes[TESidx,istart:iend]

    # use model polynomial or combined
    if 'fitfunction' not in fit.keys() or fit['fitfunction'].upper()=='POLYNOMIAL':
        # polynomial fit
        func = np.poly1d(fit['fitinfo'][0])
        f = func(Vtes)
    else:
        # combined polynomial fit
        Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1 = fit['fitinfo'][0]
        f = self.model_iv_combined(Vtes,Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1)
        
    return Vtes,f

def filter_jumps(self,I,jumplimit=2.0):
    '''
    filter out big jumps and return the remaining curve for fitting
    '''
    self.debugmsg('filtering jumps')
    npts_curve=len(I)

    # don't do anything if jumplimit not given
    if not (isinstance(jumplimit,float) or isinstance(jumplimit,int)):
        self.debugmsg('no jump filtering.  returning full range.')
        return (0,npts_curve-1)

    # find the step size between subsequent bias points
    # we make this relative to the lower point in the step
    # so that a big step is a big number
    steps=[]
    for idx in np.arange(1,npts_curve):
        stepsize=I[idx]-I[idx-1]
        if stepsize > self.zero:
            rel_stepsize = abs(stepsize/I[idx-1])
        elif stepsize < -self.zero:
            rel_stepsize = abs(stepsize/I[idx])
        else:
            rel_stepsize=1/self.zero
        steps.append(rel_stepsize)
        self.debugmsg('%i) stepsize: %.4f' % (idx,rel_stepsize))
    steps=np.array(steps)

    # find big steps 
    xpts=[]
    # don't forget to include the first and last point!
    xpts.append(0)
    meanval=steps.mean()
    for idx in range(len(steps)):
        sigma=steps[idx]/meanval
        self.debugmsg('%i) sigma stepsize: %.4f' % (idx+1,sigma))
        if sigma>jumplimit: xpts.append(idx)
    xpts.append(npts_curve-1)
    msg=''
    for idx in xpts:
        msg=str('%s %i,' % (msg,idx))
    msg='found big jumps at: '+msg
    self.debugmsg(msg)
    # we will return the largest span of non-jump data found in the curve
    maxspan=0
    maxspan_idx1=0
    maxspan_idx2=npts_curve
    for idx in range(len(xpts)-1):
        idx_next=idx+1
        span=abs(xpts[idx_next]-xpts[idx])
        if span>maxspan:
            maxspan=span
            maxspan_idx1=xpts[idx]
            maxspan_idx2=xpts[idx_next]

    # we only return the indexes of the good span
    self.debugmsg('best span of points in the curve is %i:%i' % (maxspan_idx1,maxspan_idx2))
    return maxspan_idx1,maxspan_idx2

def polynomial_fit_parameters(self,fit):
    '''
    determine the TES characteristics from the polynomial fit
    this is called from fit_iv()
    '''
    TES = fit['TES']
    TES_idx = TES_index(TES)
    R1adjust = self.R1adjust(TES)
    flip = fit['flip']
    I = self.Ites(TES,flip=flip)
    npts=len(I)

    # 2026-12-09 14:08:21 use Vtes instead of vbias
    Vtes = self.Vtes(TES,flip=flip)
    Vtes_min = Vtes.min()
    Vtes_max = Vtes.max()

    # Vinfinity is the virtual point where we calculate the offset
    
    # the coefficients of the polynomial fit
    if fit['fitfunction'].upper()=='POLYNOMIAL':
        # one polynomial was used for the entire I-V curve
        a3 = fit['fitinfo'][0][0]
        a2 = fit['fitinfo'][0][1]
        a1 = fit['fitinfo'][0][2]
        a0 = fit['fitinfo'][0][3]
    else:
        # the polynomial fit is only for the "mixed" region
        a0 = fit['fitinfo'][0][4]
        a1 = fit['fitinfo'][0][5]
        a2 = fit['fitinfo'][0][6]
        a3 = fit['fitinfo'][0][7]


    # find turning where polynomial tangent is zero (i.e. first derivative is zero)
    t1 = -a2/(3*a3)
    discriminant = a2**2 - 3*a1*a3
    if discriminant<0.0:
        fit['turning'] = [None,None]
        fit['concavity'] = [None,None]
        fit['turnover'] = None
        fit['Iturnover'] = None
        fit['inflection'] = None

    else:
        t2 = np.sqrt(discriminant)/(3*a3)
        x0_0 = t1+t2
        x0_1 = t1-t2
        fit['turning'] = [x0_0,x0_1]

        # check the concavity of the turning: up or down (+ve is up)
        fit['concavity'] = [2*a2 + 6*a3*x0_0, 2*a2 + 6*a3*x0_1]

        
    # check if we have a valid turnover point within the range
    found_turnover = False
    idx = 0
    for V0 in fit['turning']:
        concavity = fit['concavity'][idx]
        if not V0 is None:
            if (not concavity is None) and concavity>0:
                found_turnover = True
                fit['turnover'] = V0
        idx+=1
        
    if not found_turnover:
        fit['turnover'] = None
        fit['Iturnover'] = None

    n_turnings_within_range = 0
    for V0 in fit['turning']:
        if (not V0 is None) and V0>Vtes_min and V0<Vtes_max:
            n_turnings_within_range+=1     
    fit['turnings within range'] = n_turnings_within_range

    # find the inflection point between the turning points
    inflection_V = -a2/(3*a3)
    fit['inflection'] = inflection_V

    # if we're using the combined fit, then we can exit now
    if fit['fitfunction'].upper()=='COMBINED':return fit

    fit['Vsuper'] = None
    fit['Vnormal'] = None
    # the inflection point greater than turnover is the Vnormal
    if fit['turnover'] is not None and inflection_V>fit['turnover']:
        fit['Vnormal'] = inflection_V
    
    # if the inflection is between the turnover and the max bias,
    # then we fit a straight line to the final points
    # instead of using the fit all the way through
    if fit['Vnormal'] is not None and (inflection_V<Vtes_max):
        # find the corresponding points to fit
        istart = fit['istart'] + fit['curve index']*fit['npts_curve']
        iend = istart+fit['npts_curve']
        xpts = Vtes[istart:iend]
        gotit = False
        dv = xpts[1]-xpts[0]
        idx = 0
        while not gotit and idx<fit['npts_curve']:
            if (dv>0.0 and xpts[idx]>=inflection_V)\
               or (dv<0.0 and xpts[idx]<=inflection_V): 
                gotit=True
            idx+=1

        idx-=1
        if (dv>0.0):
            ibeg = istart+idx
            istop = iend
        else:
            ibeg = istart
            istop = istart+idx+1

        xpts = Vtes[ibeg:istop]
        ypts = I[ibeg:istop]
        fit['linefit xpts'] = xpts
        fit['linefit ypts'] = ypts
        self.debugmsg('polynomial_fit_parameters(%i): ibeg=%i, istop=%i' % (TES,ibeg,istop))
        linefit = np.polyfit(xpts,ypts,1,full=True)
        slope = linefit[0][0]
        b = linefit[0][1]
        if abs(slope)>self.zero:
            R1 = 1/slope
        else:
            R1 = 1/self.zero
        # offset forces the line to have I(max_bias)=max_bias (i.e. R=1 Ohm)
        Imax = slope*self.Vinfinity + b
        offset = self.Vinfinity-Imax
        fit['R1'] = R1
        self.debugmsg('polynomial_fit_parameters (2): setting R1 to %.3f' % R1)
        fit['offset'] = offset

        # get the current, according to the model, at the region transitions: Vsuper, Vnormal
        Vsuper = fit['Vsuper']
        if Vsuper is not None:
            # fit['Isuper'] = a0 + a1*Vsuper + a2*Vsuper**2 + a3*Vsuper**3 + offset
            fit['Isuper'] = a0 + a1*Vsuper + a2*Vsuper**2 + a3*Vsuper**3
        Vnormal = fit['Vnormal']
        if Vnormal is not None:
            # fit['Inormal'] = a0 + a1*Vnormal + a2*Vnormal**2 + a3*Vnormal**3 + offset
            fit['Inormal'] = a0 + a1*Vnormal + a2*Vnormal**2 + a3*Vnormal**3

        if found_turnover:
            V0 = fit['turnover']
            # fit['Iturnover'] = a0 + a1*V0 + a2*V0**2 + a3*V0**3 + offset
            fit['Iturnover'] = a0 + a1*V0 + a2*V0**2 + a3*V0**3

        fit['Vturnover'] = fit['turnover'] # for historical reasons
        return fit
        

        
    # if the above didn't work, we use the original curve fit 
    # we shift the fit curve up/down to have I(max_bias)=max_bias
    # which puts the max bias position at a point on the R=1 Ohm line
    Imax = a0 + a1*self.Vinfinity + a2*(self.Vinfinity**2) + a3*(self.Vinfinity**3)
    offset = self.Vinfinity-Imax
    fit['offset'] = offset
    if found_turnover:
        V0 = fit['turnover']
        # fit['Iturnover'] = a0 + a1*V0 + a2*V0**2 + a3*V0**3 + offset
        fit['Iturnover'] = a0 + a1*V0 + a2*V0**2 + a3*V0**3
    
    # find the tangent line of the fit to the I-V curve at the maximum bias
    # this should be equivalent to a circuit with resistance 1 Ohm
    # tangent is the first derivative of the polyfit
    slope = a1 + 2*a2*self.Vinfinity + 3*a3*(self.Vinfinity**2)
        
    # The line should have a slope equal to a circuit with resistance 1 Ohm
    if abs(slope)>self.zero:
        R1 = 1/slope
    else:
        R1 = 1/self.zero
    fit['R1'] = R1
    self.debugmsg('polynomial_fit_parameters (3): setting R1 to %.3f' % R1)
    fit['Vturnover'] = fit['turnover'] # for historical reasons
    return fit

def combined_fit_parameters(self,fit):
    '''
    determine the TES characteristics from the fit of multiple polynomials
    this is called from fit_iv()
    '''
    self.debugmsg('calling combined_fit_parameters:  ASIC%02i, TES%03i' % (self.asic,fit['TES']))
    # first of all, get the parameters from the mixed region
    fit = self.polynomial_fit_parameters(fit)
    Vturnover = fit['turnover']

    # Vinfinity is the virtual point where we calculate the offset
    
    # superconducting region and normal region
    Vsuper = fit['fitinfo'][0][0]
    Vnormal = fit['fitinfo'][0][1]
    fit['Vsuper'] = Vsuper
    fit['Vnormal'] = Vnormal
    
    # the normal resistance comes from the fit to the normal region
    c0 = fit['fitinfo'][0][8]
    c1 = fit['fitinfo'][0][9]
    R1 = 1/c1
    fit['R1'] = R1
    self.debugmsg('combined_fit_parameters (1): setting R1 to %.3f' % R1)
    
    # find offset that puts current equal to max voltage (R=1 at Vtes=Vinfinity)
    Imax = self.model_iv_normal(self.Vinfinity,c0,c1)
    offset = self.Vinfinity-Imax
    fit['offset'] = offset

    # For comparison, we calculate the intersection of the two models: super/normal
    # We expect intuitively that this is the Vturnover, but it doesn't work out that way
    a0 = fit['fitinfo'][0][2]
    a1 = fit['fitinfo'][0][3]
    b = a0-c0
    discr = b**2 + 4*c1*a1
    if discr<0.0:
        # if no intersection between the models,
        Vsupernormal = None
    else:
        v01 =  0.5*(b+np.sqrt(discr))/c1
        v02 =  0.5*(b-np.sqrt(discr))/c1
        fit['model intersection'] = (v01,v02)
        if v01>=Vsuper and v01<=Vnormal:
            Vsupernormal = v01
        else:
            Vsupernormal = v02
    fit['supernormal'] = Vsupernormal
            
    b0 = fit['fitinfo'][0][4]
    b1 = fit['fitinfo'][0][5]
    b2 = fit['fitinfo'][0][6]
    b3 = fit['fitinfo'][0][7]
    if isinstance(Vturnover,float):
        # fit['Iturnover'] = self.model_iv_mixed(Vturnover,b0,b1,b2,b3) + offset
        fit['Iturnover'] = self.model_iv_mixed(Vturnover,b0,b1,b2,b3)
    else:
        fit['Iturnover'] = None
        self.debugmsg('combined_fit_parameters: setting Iturnover to None')

    # get the current, according to the model, at the region transitions: Vsuper, Vnormal
    # fit['Isuper']  = self.model_iv_mixed(Vsuper ,b0,b1,b2,b3) + offset
    # fit['Inormal'] = self.model_iv_mixed(Vnormal,b0,b1,b2,b3) + offset
    fit['Isuper']  = self.model_iv_mixed(Vsuper ,b0,b1,b2,b3)
    fit['Inormal'] = self.model_iv_mixed(Vnormal,b0,b1,b2,b3)
    fit['Vturnover'] = fit['turnover'] # for historical reasons    
    return fit

def do_linefit(self,V,curve):
    '''
    fit a straight line
    '''
    self.debugmsg('I-V linefit.  A straight line through the whole I-V curve.')
    npts=len(V)
    polyfit=np.polyfit(V,curve,1,full=True)
    residual=polyfit[1][0]/npts
    ret={}
    ret['fitinfo']=polyfit
    ret['residual']=residual
    return ret

def do_polyfit(self,V,curve):
    '''
    fit I-V curve to polynomial degree 3
    normalize the residual to the number of points in the fit
    '''
    self.debugmsg('I-V polyfit.  Single polynomial for the whole I-V curve.')
    npts=len(V)
    polyfit=np.polyfit(V,curve,3,full=True)
    residual=polyfit[1][0]/npts
    ret={}
    ret['fitinfo']=polyfit
    ret['residual']=residual
    return ret

def do_combinedfit(self,TES,V,curve,Vsuper=None,Vnormal=None):
    '''
    fit I-V curve to a combined polynomial 
    (see model_iv_combined() below)
    '''
    self.debugmsg('calling do_combinedfit: ASIC%02i, TES%03i' % (self.asic,TES))

    # dictionary for return
    fit = {}

    '''
    # LEGACY: required for model_iv_combined()
    self.TES=TES 
    Vturnover=self.turnover(TES)
    '''
    
    npts = len(V)
    Vmax = max(V)
    Vmin = min(V)
    Vturnover_idx = np.argmin(curve)
    Vturnover = V[Vturnover_idx]
    if Vnormal is None:
        Vnormal = Vturnover + 0.5*(Vmax-Vturnover)
    if Vsuper is None:
        Vsuper = Vturnover - 0.5*(Vturnover-Vmin)

    if self.verbosity>3:
        picklename = '%s_ASIC%02i_TES%03i_do_combinedfit_curve.pkl' % (self.dataset_name,self.asic,TES)
        h = open(picklename,'wb')
        pickle.dump((V,curve),h)
        h.close()
        msg_list = ['%s ASIC%02i TES%03i I-V do_combined_fit' % (self.dataset_name,self.asic,TES)]
        msg_list.append('npts      = %i' % npts)
        msg_list.append('Vmin      = %.2e' % Vmin)
        msg_list.append('Vsuper    = %.2e' % Vsuper)
        msg_list.append('Vturnover = %.2e' % Vturnover)
        msg_list.append('Vnormal   = %.2e' % Vnormal)
        msg_list.append('Vmax      = %.2e' % Vmax)
        self.debugmsg('\n   '.join(msg_list))

    a0 = 1.0
    a1 = 1.0
    b0 = 1.0
    b1 = 1.0
    b2 = 1.0
    b3 = 1.0
    c0 = 1.0
    c1 = 1.0
    p0 = [Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1]

    popt,pcov = (None,None)
    try:
        popt,pcov = curve_fit(self.model_iv_combined,V,curve,p0=p0)
    except:
        errmsg = make_errmsg('%s ASIC%02i TES%03i ERROR!  do_combinedfit unsuccessful.' % (self.dataset_name,self.asic,TES))
        self.printmsg(errmsg,verbosity=0)

    if popt is not None:
        Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1 = popt
        
    fitinfo = [popt,pcov]
    fit['fitinfo'] = fitinfo
    fit['Vsuper'] = Vsuper
    fit['Vnormal'] = Vnormal
    fit['R1'] = 1.0/c1
    self.debugmsg('%s ASIC%02i TES%03i do_combinedfit: setting R1 to %.3f' % (self.dataset_name,self.asic,TES,1.0/c1))

    # calculate a performance measure
    Vfit = self.model_iv_combined(V,Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1)
    if np.abs(Vfit.mean())<1e-12:
        residual = 1e12
    else:
        sigma2 = ((curve-Vfit)/Vfit)**2
        residual = np.sqrt( np.sum(sigma2) )/npts
    fit['residual'] = residual

    return fit


def model_iv_super(self,V,coeff0,coeff1):
    '''
    the model of the superconducting portion of the I-V curve
    '''
    self.printmsg('DEBUG: call to model_iv_super()',verbosity=5)
    I=coeff0 + coeff1/V
    return I

def model_iv_normal(self,V,coeff0,coeff1):
    '''
    the model of the normal portion of the I-V curve
    '''
    self.printmsg('DEBUG: call to model_iv_normal()',verbosity=5)
    I=coeff0 + coeff1*V
    return I

def model_iv_mixed(self,V,coeff0,coeff1,coeff2,coeff3):
    '''
    mixed region modeled with polynomial

    LEGACY: We do not do the following!
       We impose the condition that the turnover occurs at the intersection of the super and normal models
       Turnover occurs when the tangent to the curve is zero (first derivative=0)
       0 = coeff1*Vturnover + 2*coeff2*Vturnover + 3*coeff3*Vturnover**2
       with the above we impose a relation between coeff3 and coeff2 and coeff1, knowing Vturnover
    '''
    # LEGACY: Vturnover sneaks in via a class variable.  self.TES should be assigned in fit_iv()
    #Vturnover=self.turnover(self.TES)
    
    self.printmsg('DEBUG: call to model_iv_mixed()',verbosity=5)
    #coeff3 = - (coeff1 + 2*coeff2*Vturnover)/(3*Vturnover**2)
    I=coeff0 + coeff1*V + coeff2*V**2 + coeff3*V**3
    return I

def model_iv_combined(self,V,Vsuper,Vnormal,a0,a1,b0,b1,b2,b3,c0,c1):
    '''function to fit I-V curve in three parts.  Damien Prele suggests some physics...
      1. 1/V : TES in super conducting state
      2. polynomial 2nd order to join the super to the normal state
      3. straight line in normal region

    there are 10 parameters to fit!

    BUG: The Vsuper and Vnormal remain fixed at the first guess. (or not?)

    '''
    self.printmsg('DEBUG: call to model_iv_combined()',verbosity=5)
    
    if isinstance(V,np.ndarray):
        I=np.empty(len(V))
        for idx,v in enumerate(V):
            if v<Vsuper:
                I[idx]=self.model_iv_super(v,a0,a1)
            elif v<Vnormal:
                I[idx]=self.model_iv_mixed(v,b0,b1,b2,b3)
            else:
                I[idx]=self.model_iv_normal(v,c0,c1)
        return I

    
    if V<Vsuper:
        return self.model_iv_super(V,a0,a1)
    if V<Vnormal:
        return self.model_iv_mixed(V,b0,b1,b2,b3)
    
    return self.model_iv_normal(V,c0,c1)

def fit_iv(self,TES,
           jumplimit=None,
           curve_index=None,
           fitfunction=None,
           Vsuper=None,
           Vnormal=None,
           istart=None,
           iend=None,
           R1adjust=None,
           flip=None):
    '''
    fit the I-V curve to a polynomial

    if we're cycling, we always go down-up-down or up-down-up for a single cycle
    so a single IV curve is 1/(2*ncycles)

    we work directly with the uncalibrated data.
    The fit will be used to make the final adjustments

    optional arguments: 
       jumplimit:    this is the smallest step considered to be a jump in the data
       curve_index:  force the fit to use a particular curve in the cycle, and not simply the "best" one
       fitfunction:  use a 3rd degree polynomial, or a combination of polynomials
       istart, iend: window for fitting (start and end indices)
       Vsuper:       TES voltage below which the TES is superconducting
       Vnormal:      TES voltage above which the TES is normal
       flip:         invert sign of detector response
    '''
    if R1adjust is None: R1adjust = 1.0
    if fitfunction is None: fitfunction = 'COMBINED'
    #if flip is None: flip = True # new default: 2026-12-13 14:47:09
    
    if not self.exist_iv_data():return None

    debugmsg_prefix = '%s ASIC%02i,TES%03i' % (self.dataset_name,self.asic,TES)
    self.debugmsg('%s calling fit_iv with Vsuper,Vnormal = %s, %s' % (debugmsg_prefix,str(Vsuper),str(Vnormal)))
    # LEGACY: we need this global variable for the "mixed model".  see above in model_iv_mixed().
    # self.TES = TES 
    # TES_idx = TES_index(TES)
    self.debugmsg('%s fit_iv() : R1adjust=%f' % (debugmsg_prefix,R1adjust))
    override_istart = istart
    override_iend = iend
    
    # return a dictionary with various info
    fit = {}
    fit['TES'] = TES
    fit['fitfunction'] = fitfunction.upper()
    fit['flip'] = flip

    I = self.Ites(TES,flip)
    npts = len(I)
    Vtes = self.Vtes(TES,flip)

    if self.cycle_vbias:
        ncurves = self.nbiascycles*2
    else:
        ncurves = self.nbiascycles


    ipeak0 = self.timeline_conversion['ipeak0']
    npts_curve = (self.timeline_conversion['ipeak1'] - ipeak0)//2
    
    istart = copy(ipeak0)
    while istart>0:
        istart -= npts_curve
    istart += npts_curve
    
    iend = istart + npts_curve*ncurves
    while iend>=npts:
        iend -= npts_curve
        ncurves -= 1
    fit['ncurves'] = ncurves
    fit['npts_curve'] = npts_curve
    fit['istart'] = istart

    self.debugmsg('%s number of curves: %i' % (debugmsg_prefix,ncurves))
    self.debugmsg('%s npts per curve: %i' % (debugmsg_prefix,npts_curve))
    self.debugmsg('%s first curve begins at index: %i' % (debugmsg_prefix,istart))
    
    # fit for each measured curve and find the best one
    best_residual=1./self.zero
    best_curve_index=0
    allfits=[]
    fitranges=[]
    residuals=[]
    for idx in range(ncurves):
        iend = istart+npts_curve
        msg = '%s fit_iv() cycle %i: istart=%i, iend=%i' % (debugmsg_prefix,(idx+1),istart,iend)
        self.debugmsg(msg)
        xpts = Vtes[istart:iend]
        ypts = I[istart:iend]

        # filter out the big jumps
        # the return is the range of indexes of the acceptable points
        good_start,good_end = self.filter_jumps(ypts,jumplimit)
        # check if we are overriding the jump algorithm with start and end indices
        if isinstance(override_istart,int):
            good_start = override_istart
            self.debugmsg('override of fit window.  good_start=%i' % good_start)
        if isinstance(override_iend,int):
            good_end = override_iend
            self.debugmsg('override of fit window.  good_end=%i' % good_end)
        self.debugmsg('fit_iv:  good_start,good_end=%i,%i' % (good_start,good_end))
        npts_span = good_end-good_start
        if npts_span<11:
            self.debugmsg("couldn't find a large span without jumps! Fitting the whole curve...")
            good_start = 0
            good_end = len(xpts)
            npts_span = npts_curve
        curve = ypts[good_start:good_end]
        V = xpts[good_start:good_end]

        if fitfunction.upper()=='POLYNOMIAL':
            ivfit = self.do_polyfit(V,curve)
        else:
            ivfit = self.do_combinedfit(TES,V,curve,Vsuper,Vnormal)

        residual = ivfit['residual']
        residuals.append(residual)
        allfits.append(ivfit['fitinfo'])
        fitranges.append((good_start,good_end))
        if abs(residual)<best_residual:
            best_residual = abs(residual)
            best_curve_index = idx
        istart += npts_curve

    # from now on we use the best curve fit
    # unless there is request to override with the curve_index option
    fit['best curve index'] = best_curve_index
    if not curve_index is None:
        if not isinstance(curve_index,int) or curve_index>=ncurves or curve_index<0:
            print('Invalid option for curve index:  Please give an integer between 0 and %i' % (ncurves-1))
            print('Using default:  best curve index=%i' % best_curve_index)
            curve_index = best_curve_index
    else:
        curve_index = best_curve_index
    fit['curve index'] = curve_index
    fitinfo = allfits[curve_index]
    fit['fitinfo'] = fitinfo
    fit['fit range'] = fitranges[curve_index]
    fit['residual'] = residuals[curve_index]

    # the next parameters require physical units, but don't use the values determined by the I-V fit (will cause recursion)
    self.assign_physical_units(use_iv_filter=False)
    if fitfunction.upper()=='POLYNOMIAL':
        fit = self.polynomial_fit_parameters(fit)
    else:
        fit = self.combined_fit_parameters(fit)

    keys = ', '.join(list(fit.keys()))
    self.debugmsg('returning from fit_iv() with keys: %s' % keys)
    return fit


def draw_iv(self,I,Vtes=None,colour='blue',axis=None,label=None):
    '''
    draw an individual I-V curve
    '''
    if Vtes is None: return None
    if axis is None: axis = plt.gca()
    # if self.cycle_vbias:
    #     # plot down and up voltage with different linestyles
    #     mid = int(len(Vtes)/2)
    #     axis.plot(Vtes[0:mid],I[0:mid],linestyle='solid', color=colour)
    #     axis.plot(Vtes[mid:-1], I[mid:-1], linestyle='dashed',color=colour)
    #     return

    info = {'Vtes':Vtes, 'Ites':I}
    axis.plot(Vtes,I,color=colour)
    return info

def setup_plot_iv(self,TES,xwin=True):
    ttl_list = ['QUBIC I-V curve for ASIC%2i, TES#%3i (%s)' % (TES,self.asic,self.obsdate.strftime('%Y-%b-%d %H:%M UTC'))]
    if self.temperature is None:
        tempstr = 'unknown'
    else:
        tempstr = '%.0f mK' % (1000*self.temperature)
    ttl_list.append('Array %s, Temperature %s' % (self.detector_name,tempstr))
    if self.timeline_conversion['use_iv_filter']:
        ttl_list.append('physical units assigned using I-V fit parameters')
    ttl = '\n'.join(ttl_list)
    
    if xwin: plt.ion()
    else: plt.ioff()
    fig = plt.figure()
    ax = fig.add_axes((0.05,0.07,0.88,0.83))
    figure_window_title(fig,ttl)
    fig.suptitle(ttl,fontsize=12)
    ax.set_xlabel('V$_{TES}$ / V')
    ax.set_ylabel('Current  /  Amp')
    return fig,ax

def oplot_iv(self,TES,label=None,best=True,axis=None):
    Ites = self.Ites(TES)
    Vtes = self.Vtes(TES)
    if best:
        istart,iend = self.selected_iv_curve(TES)
        Ites = Ites[istart:iend]
        Vtes = Vtes[istart:iend]
    self.debugmsg('oplot_iv() shapes of Ites, Vtes: %s, %s' % (Ites.shape,Vtes.shape))
    return self.draw_iv(Ites,Vtes=Vtes,label=label,axis=axis)

def plot_iv(self,TES=None,multi=False,xwin=True,best=True,shift_model=False):
    '''
    plot the I-V curve.
      keywords:
        TES: the TES number to plot.  If "None" then plot all in the plot of the focal plane
        multi: plot all the TES I-V curves in a multi-window plot
        xwin: plot to the screen (or not)
        best: plot only the "best" curve if there are multiple I-V curves
    '''
    filterinfo = self.filterinfo(TES)
    if filterinfo is None:return None
    
    if multi or TES is None: return self.plot_iv_multi()

    retval = {}
    self.debugmsg('plotting I-V curve for TES %i' % TES)
    TES_idx = TES_index(TES)
    fit = filterinfo['fit']
    
    fig,ax = self.setup_plot_iv(TES,xwin)
    retval['fig'] = fig

    # identify which fit function was used
    if 'fitfunction' not in fit.keys():
        fit['fitfunction'] = 'POLYNOMIAL'
    txt = 'fit function = %s' % fit['fitfunction']
    
    offset = self.offset(TES)
    txt += '\noffset=%.4e' % offset

    R1 = self.R1(TES)
    if R1 is not None: txt += '\ndynamic normal resistance:  R$_1$=%.4f $\\Omega$' % R1

    
    oplot_info = self.oplot_iv(TES,axis=ax,best=best)
    Ibot = min(oplot_info['Ites'])
    Itop = max(oplot_info['Ites'])
    Irange = Itop-Ibot
    I_plot_window = [Ibot-0.5*Irange,Itop+0.1*Irange]
    ax.set_ylim(I_plot_window)

    Vturnover = self.turnover(TES)
    Iturnover = self.Iturnover(TES)
        
    # draw a line tangent to the fit at the highest Vbias
    # I0 here is the current extrapolated to Vbias=0
    tangent_info = self.draw_tangent(TES)
    

    # draw a fit to the I-V curve
    txt += '\nfit residual: %.4e' % filterinfo['residual']
    Vmodel,Imodel = self.fitted_iv_curve(TES)

    # shift model to match Iturnover.
    # This is necessary if we run the fit multiple times, using the output from the previous fit to adjust the physical units
    # which is not a good idea.  It's artificially adjusting the detector response and doesn't give an accurate measurement.
    # (note added 2026-12-21 14:49:40)
    model_offset = None
    if self.timeline_conversion['use_iv_filter']:        
        model_offset = offset
    if shift_model:
        model_offset = Ibot - min(Imodel)
    if model_offset is not None:
        self.printmsg('model offset = %.2e' % model_offset,verbosity=2)
        Imodel += model_offset
    ax.plot(Vmodel,Imodel,linestyle='dashed',color='red',label='model')

    # draw the curve fitting the super conducting region
    if fit['fitfunction'].upper()=='COMBINED':
        a0 = fit['fitinfo'][0][2]
        a1 = fit['fitinfo'][0][3]
        Isuper = self.model_iv_super(Vmodel,a0,a1)
        if model_offset is not None:
            Isuper += model_offset
        ax.plot(Vmodel,Isuper,linestyle='dashed',color='magenta',label='model superconducting region')

        # redefine Ibot as the intersection of the super/normal models.
        Vsupernormal = fit['supernormal']
        if isinstance(Vsupernormal,float):
            Ibot = self.model_iv_super(Vsupernormal,a0,a1)
            if model_offset is not None:
                Ibot += model_offset

        Vsuper = fit['Vsuper']
        Vnormal = fit['Vnormal']
        ax.axvline(Vsuper,linestyle='dashed',color='cyan')
        plt.text(Vsuper,Itop,'Superconducting  \nregion  ',ha='right',va='top',fontsize=12)
        ax.axvline(Vnormal,linestyle='dashed',color='cyan')
        plt.text(Vnormal,Itop,'  Normal\n  region',ha='left',va='top',fontsize=12)
        ax.axvline(Vsupernormal,linestyle='dotted',color='lightgreen')

    # draw vertical lines to show the range used for the fit
    if 'fit range' in fit.keys():
        fit_istart,fit_iend = fit['fit range']
        istart,iend = self.selected_iv_curve(TES)
        Vtes = self.timeline_Vtes[TES_idx,istart:iend]
        fit_vstart = Vtes[fit_istart]
        fit_vend = Vtes[fit_iend]
        ax.axvline(fit_vstart,color='red',linestyle='dashed')
        ax.axvline(fit_vend,color='red',linestyle='dashed')
    

    # note the turnover point
    if Vturnover is None:
        txt += '\nNo turnover!'
    else:
        ax.axvline(Vturnover,linestyle='dashed',color='green')
        txt += '\nVturnover=%.2f$\\mu$V' % (Vturnover*1e6)
        # Iturnover is the current at Vturnover
        if 'Iturnover' in fit.keys():
            Iturnover = fit['Iturnover']
        else:
            Iturnover = Ibot
        txt += '\nI$_\\mathrm{turnover}$=%.2f $\\mu$A' % (Iturnover*1e6)
        

    # add room temp results, if loaded
    if self.transdic is not None:
        PIX=tes2pix(TES,self.asic)
        # self.debugmsg('table lookup for PIX=%i' % PIX)
        entry=self.lookup_TEStable(key='PIX',value=PIX)
        R300=entry['R300']
        if isinstance(R300,float):
            R300str='%.2f $\\Omega$' % R300
        else:
            R300str=R300
        txt += '\nRoom Temperature Resistance: %s' % R300str
        openloop=entry['OpenLoop']
        txt += '\nOpen Loop Test:  %s' % openloop
    
    is_good = self.is_good_iv(TES)
    comment = filterinfo['comment']
    if not is_good:txt += '\nFlagged as BAD:  %s' % comment

    # write out the comments
    text_x=0.98
    text_y=0.02
    boxprops = dict(boxstyle='round', facecolor='wheat', alpha=0.5)
    ax.text(text_x,text_y,txt,va='bottom',ha='right',fontsize=10,transform = ax.transAxes,bbox=boxprops)
    ax.legend(loc='lower left',bbox_to_anchor=(0.02, 0.02),fontsize=10)
    pngname = 'TES%03i_IV_array-%s_ASIC%i_%s.png' % (TES,self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    retval['pngname'] = pngname
    fig.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    return retval


def plot_pv(self,TES,xwin=True):
    '''
    plot the power vs voltage curve for the TES
    '''
    retval = {}
    ttl = 'QUBIC P-V curve for TES#%3i (%s)' % (TES,self.obsdate.strftime('%Y-%b-%d %H:%M UTC'))
    if self.temperature is None:
        tempstr = 'unknown'
    else:
        tempstr = '%.0f mK' % (1000*self.temperature)
    subttl = 'Array %s, ASIC #%i, Pixel #%i, Temperature %s' % (self.detector_name,self.asic,tes2pix(TES,self.asic),tempstr)
    if xwin: plt.ion()
    else: plt.ioff()
    fig,ax = plt.subplots(1,1)
    retval['fig'] = fig
    figure_window_title(fig,ttl)
    fig.suptitle(ttl+'\n'+subttl,fontsize=16)
    ax.set_xlabel('V$_\\mathrm{TES}$  /  V')
    ax.set_ylabel('P$_\\mathrm{TES}$  /  A')

    istart,iend = self.selected_iv_curve(TES)
    Ptes = self.Ptes(TES)[istart:iend]
    Vtes = self.Vtes(TES)[istart:iend]
    ax.plot(Vtes,Ptes)
    
    pngname = 'TES%03i_PV_array-%s_ASIC%i_%s.png' % (TES,self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    retval['pngname'] = pngname
    fig.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    return retval
    
def plot_rp(self,TES,xwin=True):
    if self.R1(TES) is None:
        print('No normal resistance estimate.')
        return None

    retval = {}

    istart,iend = self.selected_iv_curve(TES)
    
    Rn_ratio = self.Rn_ratio(TES)[istart:iend]
    Ptes = self.Ptes(TES)[istart:iend]
    Pbias = self.Pbias(TES)
    lbl = 'P$_\\mathrm{bias}=$%.2f $p$W' % 1e12*Pbias

    Rmin = min(Rn_ratio)
    Rmax = max(Rn_ratio)
    Rspan = Rmax-Rmin
    plot_Rmin = Rmin-0.2*Rspan
    plot_Rmax = 100.
    
    Pmin = min(Ptes)
    Pmax = max(Ptes)
    Pspan = Pmax-Pmin
    plot_Pmin = Pmin-0.05*Pspan
    plot_Pmax = Pmax+0.2*Pspan
    
    ttl = str('QUBIC R-P curve for TES#%3i (%s)' % (TES,self.obsdate.strftime('%Y-%b-%d %H:%M UTC')))
    if self.temperature is None:
        tempstr = 'unknown'
    else:
        tempstr = str('%.0f mK' % (1000*self.temperature))
    subttl = str('Array %s, ASIC #%i, Pixel #%i, Temperature %s' % (self.detector_name,self.asic,tes2pix(TES,self.asic),tempstr))
    if xwin: plt.ion()
    else: plt.ioff()
    fig,ax = plt.subplots(1,1)
    retval['fig'] = fig
    figure_window_title(fig,ttl)
    fig.suptitle(ttl+'\n'+subttl,fontsize=16)
    ax.set_xlabel('P$_\\mathrm{TES}$  /  $p$W')
    ax.set_ylabel('$\\frac{R_\\mathrm{TES}}{R_\\mathrm{normal}}$ / %')

    ax.plot(Ptes,Rn_ratio)
    ax.plot([Pbias,Pbias],[0,90],linestyle='dashed',color='green')
    ax.plot([plot_Pmin,Pbias],[90,90],linestyle='dashed',color='green')
    ax.set_xlim([plot_Pmin,plot_Pmax])
    ax.set_ylim([plot_Rmin,plot_Rmax])

    text_x=0.98
    text_y=0.02
    boxprops = dict(boxstyle='round', facecolor='wheat', alpha=0.5)
    ax.text(text_x,text_y,lbl,va='bottom',ha='right',fontsize=10,transform = ax.transAxes,bbox=boxprops)
    
    pngname = 'TES%03i_RP_array-%s_ASIC%i_%s.png' % (TES,self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    retval['pngname'] = pngname
    fig.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    return retval


def responsivity_func(self,Vtes,I,f_prime):
    '''
    the responsivity is dI/dP

    f_prime is the derivative of the model I=f(Vbias), dI/dVbias = f'(Vbias) at the point I,Vtes
    for more details see calculate_responsivity() below
    '''
    responsivity = 1.0/( I*self.Rshunt * (1.0/(self.Rbias*f_prime) - 1) + Vtes )
    return responsivity

def conductance_func(self,f_prime):
    '''
    the conducance G0

    f_prime is the derivative of the model I=f(Vbias), dI/dVbias = f'(Vbias) at the point I,Vbias
    for more details see calculate_responsivity() below
    '''
    G0=1.0/( self.Rshunt*(1.0/(self.Rbias*f_prime) - 1) )
    return G0

def etf_func(self,Vtes,I,f_prime):
    '''
    the Electro Thermal Feedback 
    also called Li
    Li = (Z0-R0)/(Z0+R0)

    f_prime is the derivative of the model I=f(Vbias), dI/dVbias = f'(Vbias) at the point Vbias, I
    for more details see calculate_responsivity() below
    '''
    if not self.exist_iv_data():
        self.printmsg('No I-V data!')
        return None

    if np.abs(f_prime)<1e-9: # infinite impedence.  ETF -> 1.0
        return 1.0

    if np.abs(I)<1e-9: # infinite resistance.  ETV -> -1.0
        return -1.0

    
    R0 = Vtes/I
    G0 = self.conductance_func(f_prime)
    Z0 = 1/G0
    
    etf =  (Z0-R0)/(Z0+R0)
    return etf
    

def calculate_responsivity(self,TES,npts_region=500,window_size=51,filter_sigma=10):
    '''
    plot the responsivity of the TES

    The formula is:
      Si = -1/2Vbias * (Z0-R0)/(Z0+RL)                       [Eq.1]

      with
        Z0 = dVtes/dI = the slope of the curve at the point (Vtes,I)
        R0 = Vtes/I (at the point (Vtes,I)
        RL = Rshunt + Rparasitic = Rshunt + (approx) 10e-3 Ohm

        Vtes = Rshunt * (Vbias/Rbias-I)                      [Eq.2]
        dVtes/dP = Rshunt * ( (dVbias/dP)/Rbias - dI/dP )    [Eq.3]
        dVtes/dI = Rshunt * ( (dVbias/dI)/Rbias - 1 )        [Eq.4]

    # NOTE: at turnover, dV/dI becomes infinite (slope zero in the I-V curve)
    We can rewrite the formula in terms of Conductance (G0) rather than Resistance (Z0)

    Si = -1/2Vbias * (1-R0*G0)/(1-RL*G0)                     [Eq.5]

    with
       G0 = dI/dVtes = the slope of the curve at the point (Vtes,I)



    Is the above formula correct?
    Shih-Fu Lee et al (1998) give the definition:
    
    Si = dI/dP
    I  = P/Vtes
    dI/dP = 1/Vtes * ( 1 - (P/Vtes) dVtes/dP )               [Eq.6]

    and then substituting [Eq.3]

    dI/dP = 1/(Vtes-1) * (1 - I * Rshunt * (dVbias/dP)/Rbias) [Eq.7]


    in each region, we have 
      I=f(Vbias)
    so
      dI/dP = dVbias/dP f'(Vbias)

    and substituting into [Eq.7] and rearranging gives:

      dI/dP = [ IRshunt (1/Rbias f'(Vbias) - 1) + Vtes ]^-1    [Eq.8]
      

    # NOTE: the modelling gives the current in uA (crap programming, sorry)
    in the super region,
        I = f(Vbias)  = C0 + C1/Vbias
            f'(Vbias) = -C1/Vbias**2

        C0 has units of A
        C1 has units of V * uA
    
    in the overlap region
        I = f(Vbias)  = C0 + C1*Vbias + C2*Vbias**2 + C3*Vbias**3
            f'(Vbias) = C1 + 2*C2*Vbias + 3*C3*Vbias**2

        C0 has units of A
        C1 has units of A/V
        C2 has units of A/V^2
        C3 has units of A/V^3

     in the normal region
        I = f(Vbias)  = C0 + C1Vbias
            f'(Vbias) = C1

        C0 has units of A
        C1 has units of A/V

    '''
    if TES is None or TES<1 or TES>self.NPIXELS:
        print("Please enter a valid TES number")
        return None
    
    filterinfo = self.filterinfo(TES)
    if filterinfo is None: return None

    if not filterinfo['fit']['fitfunction'].upper()=='COMBINED':
        print("I need to have the COMBINED model.  Please rerun the filter and select COMBINED for the fitfunction.")
        return None


    istart,iend = self.selected_iv_curve(TES)
    Ites = self.Ites(TES)[istart:iend]
    Vtes = self.Vtes(TES)[istart:iend]
    Ptes = self.Ptes(TES)[istart:iend]
    Vbias = self.timeline_vbias[istart:iend]

    RL = self.Rshunt + 10e-3


    # some parameters
    fitparms = filterinfo['fit']['fitinfo'][0]
    Vturnover_TES = self.turnover(TES)
    Iturnover_TES = filterinfo['fit']['Iturnover']
        
    Ioffset_TES = self.offset(TES)
    Vsuper = filterinfo['fit']['Vsuper']
    Isuper = filterinfo['fit']['Isuper']
    Vnormal = filterinfo['fit']['Vnormal']

    # take npts_region points in each region: super,combined,normal
    dVscale = 1./npts_region
    responsivitymodel = []
    Vmodel = []
    G0model = []
    Imodel = []
    ETFmodel = []

    # super region
    range_min = Vtes.min()
    range_max = Vsuper
    rangemask = (Vtes>=range_min) & (Vtes<=range_max)
    dV = dVscale*(range_max-range_min)
    V = range_min
    C0 = fitparms[2] # units of Amps
    C1 = fitparms[3] # units of Amps * Volt
    Isuper_TES = self.model_iv_super(Vsuper,C0,C1) + Ioffset_TES
    # Vsuper_TES = self.Vbias2Vtes(Vsuper,Isuper_TES)
    Vsuper_TES = Vsuper
    for V in Vtes[rangemask]:
        I = self.model_iv_super(V,C0,C1) + Ioffset_TES
        Imodel.append(I)
        f_prime = -C1/V**2
        R0 = V/I
        G0 = self.conductance_func(f_prime)
        Si = self.responsivity_func(V,I,f_prime)
        Li = self.etf_func(V,I,f_prime)
        responsivitymodel.append(Si)
        Vmodel.append(V)
        G0model.append(G0)
        ETFmodel.append(Li)

    # mixed region
    range_min = Vsuper
    range_max = Vnormal
    rangemask = (Vtes>=range_min) & (Vtes<=range_max)
    dV = dVscale*(range_max-range_min)
    V = range_min
    C0 = fitparms[4] # units of Amps
    C1 = fitparms[5] # units of Amps/Volt
    C2 = fitparms[6] # units of Amps/Volt^2
    C3 = fitparms[7] # units of Amps/Volt^3
    Inormal_TES = self.model_iv_mixed(V,C0,C1,C2,C3) + Ioffset_TES
    # Vnormal_TES = self.Vbias2Vtes(Vnormal,Inormal_TES)
    Vnormal_TES = Vnormal
    for V in Vtes[rangemask]:
        I = self.model_iv_mixed(V,C0,C1,C2,C3) + Ioffset_TES
        Imodel.append(I)
        f_prime = C1 + 2*C2*V + 3*C3*V**2
        R0 = V/I
        G0 = self.conductance_func(f_prime)
        Si = self.responsivity_func(V,I,f_prime)
        Li = self.etf_func(V,I,f_prime)
        responsivitymodel.append(Si)
        Vmodel.append(V)
        G0model.append(G0)
        ETFmodel.append(Li)
        
    # normal region
    range_min = Vnormal
    range_max = Vtes.max()
    rangemask = (Vtes>=range_min) & (Vtes<=range_max)
    dV = dVscale*(range_max-range_min)
    V = range_min
    vbias = np.arange(range_min,range_max,dV)
    C0 = fitparms[8] * 1e-6 # units of Amps
    C1 = fitparms[9] * 1e-6 # units of Amps/Volt
    for V in Vtes[rangemask]:
        I = self.model_iv_normal(V,C0,C1) + Ioffset_TES
        Imodel.append(I)
        f_prime = C1
        R0 = V/I
        G0 = self.conductance_func(f_prime)
        Si = self.responsivity_func(V,I,f_prime)
        Li = self.etf_func(V,I,f_prime)
        responsivitymodel.append(Si)
        Vmodel.append(V)
        G0model.append(G0)
        ETFmodel.append(Li)

    # convert to numpy arrays
    Vmodel = np.array(Vmodel)
    responsivitymodel = np.array(responsivitymodel)
    ETFmodel = np.array(ETFmodel)
    Imodel = np.array(Imodel)
    G0model = np.array(G0model)

    # Now make the calculation based on the smoothed measurement, instead of using the model
    
    # make sure window_size is an odd number
    if window_size % 2 == 0:window_size+=1
    window = np.hanning(window_size)
    Ismooth = np.convolve(window/window.sum(),Ites,mode='valid')
    Vsmooth = Vtes[window_size//2:-window_size//2]
    if Vsmooth.size != Ismooth.size:
        npts_diff = Vsmooth.size-Ismooth.size
        self.debugmsg('applying correction for unequal windows: npts_diff=%i' % npts_diff)
        Vsmooth = Vtes[npts_diff+window_size//2:-window_size//2]
    npts_smooth = Vsmooth.size
    G0 = np.gradient(Ismooth,Vsmooth)
    Z0 = 1/G0
    R0 = Vsmooth/Ismooth
    Psmooth = Ismooth*Vsmooth
    responsivity = np.gradient(Ismooth,Psmooth)
    ETF = (Z0-R0)/(Z0+R0)
    
    self.debugmsg('min(G0model),max(G0model)=%.4e,%.4e' % (min(G0model),max(G0model)))
    V,Imodel_intrinsic = self.fitted_iv_curve(TES)
    #Imodel_intrinsic*=1.0e-6
    Pmodel = Imodel_intrinsic*Vtes

    retval={}
    retval['TES'] = TES
    retval['asic'] = self.asic

    retval['window_size'] = window_size
    retval['npts_smooth'] = npts_smooth

    retval['Vbias'] = Vbias
    retval['Vtes'] = Vtes
    retval['Vmodel'] = Vmodel
    retval['Vsmooth'] = Vsmooth

    retval['Vsuper_TES'] = Vsuper_TES
    retval['Vturnover_TES'] = Vturnover_TES
    retval['Vnormal_TES'] = Vnormal_TES

    retval['Imodel'] = Imodel
    retval['Imodel_intrinsic'] = Imodel_intrinsic
    retval['I'] = Ites
    retval['Ismooth'] = Ismooth

    retval['responsivitymodel'] = responsivitymodel
    retval['responsivity'] = responsivity

    retval['Pmodel'] = Pmodel
    retval['P'] = Ptes

    retval['G0'] = G0
    retval['G0model'] = G0model

    retval['Z0'] = Z0
    retval['Z0model'] = 1/G0model

    retval['ETF'] = ETF
    retval['ETFmodel'] = ETFmodel

    return retval

def plot_fom(self,response=None,fom='responsivity',
                      TES=1,xwin=True,npts_region=500,window_size=51,filter_sigma=10,
                      plot_model=True,rmax=None,rmin=None):

    '''
    plot the Figure of Merit:  responsivity or ETF or G0 or Z0
    the item plotted is given by the fom keyword
    '''
    if response is None:
        response = self.calculate_responsivity(TES,npts_region,window_size,filter_sigma)

    if response is None:
        return None

    if fom not in response.keys():
        self.printmsg("Please give a valid parameter to plot using the `fom' keyword")
        return response    

    TES = response['TES']
    asic = response['asic']
    
    # rescale V axis to uV
    Vmodel = response['Vmodel']
    Vsuper_TES = response['Vsuper_TES']
    Vnormal_TES = response['Vnormal_TES']

    npts_smooth = response['npts_smooth']
    Vsmooth = response['Vsmooth']
    Vtes = response['Vtes']
    Ismooth = response['Ismooth']
    Vbias = response['Vbias']
    Vturnover_TES = response['Vturnover_TES']

    ttl = 'QUBIC %s curve for TES#%3i (%s)' % (fom,TES,self.obsdate.strftime('%Y-%b-%d %H:%M UTC'))
    if self.temperature is None:
        tempstr='unknown'
    else:
        tempstr = '%.0f mK' % (1000*self.temperature)
    subttl = 'Array %s, ASIC #%i, Pixel #%i, Temperature %s' % (self.detector_name,self.asic,tes2pix(TES,self.asic),tempstr)
    if xwin: plt.ion()
    else: plt.ioff()
    fig,ax = plt.subplots(1,1)
    response['fig'] = fig
    figure_window_title(fig,ttl)
    fig.suptitle(ttl+'\n'+subttl,fontsize=16)
    ax.set_xlabel('TES Voltage  /  V')
    if fom=='responsivity':
        lbl = 'S$_\\mathrm{i}$  /  A$\\cdot\\mathrm{W}^{-1}$'
    elif fom=='ETF':
        lbl = 'L$_\\mathrm{i}$'
    elif fom=='P':
        lbl = 'P / W'
    elif fom=='G0':
        lbl = 'G / $\\Omega^{-1}$'
    elif fom=='Z0':
        lbl = 'Z / $\\Omega$'
    else:
        lbl = '%s' % fom
    ax.set_ylabel(lbl)

    plot_xrange = max(Vmodel)-min(Vmodel)
    ax.set_xlim([min(Vmodel)-0.1*plot_xrange,max(Vmodel)+0.1*plot_xrange])

    # filter out the noisy first part
    middle = response[fom][npts_smooth//5:-npts_smooth//5]
    std_dev = middle.std()
    start_idx = 0
    for idx,val in enumerate(response[fom][:-npts_smooth//5]):
        if abs(val/std_dev) > filter_sigma:start_idx=idx
    ax.plot(Vsmooth[start_idx:],response[fom][start_idx:],label='%s from data' % fom)
    
    # y axis limits
    top = max(response[fom][start_idx:])
    bot = min(response[fom][start_idx:])
    if not rmin is None: bot = rmin
    if not rmax is None: top = rmax
    plot_yrange = top-bot
    ax.set_ylim([bot-0.1*plot_yrange,top+0.1*plot_yrange])

    # draw vertical lines showing the three regions
    ax.plot([Vsuper_TES,Vsuper_TES],[bot,top],linestyle='dashed',color='green')
    plt.text(Vsuper_TES,top,'Superconducting  \nregion  ',ha='right',va='top',fontsize=12,color='green')
    ax.plot([Vnormal_TES,Vnormal_TES],[bot,top],linestyle='dashed',color='green')
    plt.text(Vnormal_TES,top,'  Normal\n  region',ha='left',va='top',fontsize=12,color='green')


    if plot_model:
        modelfom = '%smodel' % fom
        ax.plot(Vmodel,response[modelfom],label='%s from model' % fom)


    if fom=='responsivity':
        ax.plot(Vbias,0.5/Vtes,label='$\\dfrac{1}{2\\mathrm{V}_\\mathrm{TES}}$',color='red')

    # draw a vertical line at the turnover
    if not Vturnover_TES is None:
        Vturnover=1e6*Vturnover_TES
        turnover_label='V$_\\mathrm{turnover}$=%.3f $\\mu$V' % Vturnover
        ax.plot([Vturnover,Vturnover],[bot,top],linestyle='dashed',color='blue',label=turnover_label)

    ax.legend()

    
    pngname='TES%03i_%s_Array-%s_ASIC%i_%s.png'\
                % (TES,fom,self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    response['pngname'] = pngname
    plt.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')

    
    return response



def plot_ip(self,TES,xwin=True):
    '''
    plot Current vs Power for the TES
    '''

    if not self.exist_iv_data():return None
    filterinfo = self.filterinfo(TES)
    if filterinfo is None:return None    
    
    istart,iend = self.selected_iv_curve(TES)

    # data
    Ites = self.Ites(TES)[istart:iend] # Amp
    Ptes = self.Ptes(TES)[istart:iend] # Watt

    # model
    Vmodel,Imodel = self.fitted_iv_curve(TES)
    Imodel = Imodel
    Pmodel = Imodel*Vmodel

    # turnover
    Pturnover=None
    Vturnover=self.turnover(TES)
    Iturnover=self.Iturnover(TES)

    # bias voltage at boundary between super region and overlap region
    Vsuper = filterinfo['fit']['Vsuper']
    Isuper = filterinfo['fit']['Isuper']
    Psuper = Isuper*Vsuper

    # bias voltage at boundary between overlap region and normal region
    Vnormal = filterinfo['fit']['Vnormal']
    Inormal = filterinfo['fit']['Inormal']
    Pnormal = Inormal*Vnormal
    
    Imin = min(Ites)
    Imax = max(Ites)
    Ispan = Imax-Imin
    plot_Imin = Imin-0.2*Ispan
    plot_Imax = Imax+0.2*Ispan
    
    Pmin = min(Ptes)
    Pmax = max(Ptes)
    Pspan = Pmax-Pmin
    plot_Pmin = Pmin-0.05*Pspan
    plot_Pmax = Pmax+0.2*Pspan
    
    ttl = str('QUBIC I-P curve for TES#%3i (%s)' % (TES,self.obsdate.strftime('%Y-%b-%d %H:%M UTC')))
    if self.temperature is None:
        tempstr = 'unknown'
    else:
        tempstr = str('%.0f mK' % (1000*self.temperature))
    subttl = str('Array %s, ASIC #%i, Pixel #%i, Temperature %s' % (self.detector_name,self.asic,tes2pix(TES,self.asic),tempstr))
    if xwin: plt.ion()
    else: plt.ioff()
    fig,ax = plt.subplots(1,1)
    figure_window_title(fig,ttl)
    fig.suptitle(ttl+'\n'+subttl,fontsize=16)
    ax.set_xlabel('P$_\\mathrm{TES}$  /  Watt')
    ax.set_ylabel('I$_\\mathrm{TES}$  /  Amp')

    ax.plot(Ptes,Ites,label='data')
    ax.plot(Pmodel,Imodel,label='model')

    # show turnover
    if not Pturnover is None:
        turnover_label = 'I$_\\mathrm{turnover}$=%.3f$\\mu$A, P$_\\mathrm{turnover}$=%.3fpW' % (Iturnover,Pturnover)
        ax.plot([Pturnover,Pturnover],[plot_Imin,Iturnover],linestyle='dashed',color='red',label=turnover_label)
        ax.plot([plot_Pmin,Pturnover],[Iturnover,Iturnover],linestyle='dashed',color='red')

    # show boundaries
    if Psuper is not None:
        ax.plot([Psuper,Psuper],[plot_Imin,plot_Imax],linestyle='dashed',color='green')
        plt.text(Psuper,plot_Imax,'Superconducting  \nregion  ',ha='right',va='top',fontsize=10,color='green')
    if Pnormal is not None:
        ax.plot([Pnormal,Pnormal],[plot_Imin,plot_Imax],linestyle='dashed',color='green')
        plt.text(Pnormal,plot_Imax,'  Normal\n  region',ha='left',va='top',fontsize=10,color='green')
        
    ax.set_xlim([plot_Pmin,plot_Pmax])
    ax.set_ylim([plot_Imin,plot_Imax])
    ax.legend()
    
    pngname = 'TES%03i_IP_array-%s_ASIC%i_%s.png' % (TES,self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))
    plt.savefig(pngname,format='png')
    if xwin: plt.show()
    else: plt.close('all')
    return fig,ax

def filter_iv(self,TES,
              R1adjust=None,
              R1_limit=None,
              residual_limit=None,
              abs_amplitude_limit=None,
              rel_amplitude_limit=None,
              bias_margin=None,
              ignore_turnover=None,
              jumplimit=None,
              curve_index=None,
              fitfunction=None,
              Vsuper=None,
              Vnormal=None,
              istart=None,
              iend=None,
              flip=None):
    '''
    determine if this is a good TES from the I-V curve
    '''

    ### defaults:  We do it this way so that higher level functions can put None ###
    ###            see filter_iv_all() here and in fpmethods
    if R1adjust is None: R1adjust = 1.0
    if R1_limit is None: R1_limit = 10.0
    if residual_limit is None: residual_limit = 3.0
    if abs_amplitude_limit is None: abs_amplitude_limit = 0.01e-06
    if rel_amplitude_limit is None: rel_amplitude_limit = 0.1e-06
    if bias_margin is None: bias_margin = 0.0
    if fitfunction is None: fitfunction = 'COMBINED'
    # take flip default from self.timeline_conversion
    #if flip is None: flip = True # new default: 2026-12-13 14:48:17
    if ignore_turnover is None: ignore_turnover = False

    # LEGACY:  in case we use the model which requires known Vturnover (see fit_iv)
    # self.TES = TES 
    # TES_idx = TES_index(TES)

    # reset the filterinfo to avoid confusion regarding offset used in Ites and Vtes
    self.assign_filterinfo(TES,None)
    
    # dictionary to return stuff
    ret = {}
    ret['R1adjust'] = R1adjust
    self.debugmsg('filter_iv() : R1adjust=%f' % R1adjust)
    ret['TES'] = TES
    ret['is_good'] = True
    ret['comment'] = 'no comment'
    ret['ignore_turnover'] = ignore_turnover
    ret['flip'] = flip

    # fit to the chosen model. The fit will be for the best measured curve if it's cycled bias
    fit = self.fit_iv(TES,jumplimit,curve_index,fitfunction,Vsuper,Vnormal,istart,iend,R1adjust,flip=flip)
    ret['fit'] = fit
    residual = fit['residual']
    ret['residual'] = residual
    offset = fit['offset']
    ret['offset'] = offset
    Ites = self.Ites(TES)
    ret['turnover'] = fit['turnover']
    R1 = fit['R1']
    ret['R1'] = R1

    ##########################
    # filter out bad detectors
    ##########################

    # negative normal resistance is bad
    if R1<0.0:
        ret['is_good'] = False
        ret['comment'] = 'negative normal resistance'
        return self.assign_filterinfo(TES,ret)

    # big normal resistance is bad
    if R1>R1_limit:
        ret['is_good'] = False
        ret['comment'] = 'high normal resistance'
        return self.assign_filterinfo(TES,ret)
    
    # is it a good fit?
    if residual>residual_limit:
        ret['is_good'] = False
        ret['comment'] = 'bad poly fit'
        return self.assign_filterinfo(TES,ret)
    
    # small amplitude is rejected
    # we use the best curve as determined by the fit unless curve_index was specified
    curve_index = fit['curve index']
    npts = fit['npts_curve']
    istart = npts*curve_index
    iend = npts*(curve_index+1)
    meanval = Ites[istart:iend].mean()
    maxval = max(Ites[istart:iend])
    minval = min(Ites[istart:iend])
    spread = abs(maxval-minval)
    self.debugmsg('maxval=%f, minval=%f, abs amplitude=%f' % (maxval,minval,spread))
    ret['abs_amplitude'] = spread
    if spread<abs_amplitude_limit:
        ret['is_good'] = False
        ret['comment'] = 'current too low'
        return self.assign_filterinfo(TES,ret)
        
    # peak to peak amplitude
    rel_amplitude = abs(spread/meanval)
    ret['rel_amplitude'] = rel_amplitude
    if rel_amplitude<rel_amplitude_limit:
        ret['is_good'] = False
        ret['comment'] = 'current peak-to-peak too small'
        return self.assign_filterinfo(TES,ret)

    # check for valid turnover, unless asked to ignore it
    ret['turnover'] = fit['turnover']
    if not ignore_turnover:
        # do we find a valid turnover for the Vbias?
        if fit['turning'] is None or fit['turnover'] is None:
            ret['is_good'] = False
            ret['comment'] = 'no turnover'
            return self.assign_filterinfo(TES,ret)

        # is the operational point (the turnover) within the acceptable range?
        acceptable_Vtes_min = 1e-6*(self.bias_factor*self.min_bias+bias_margin)
        acceptable_Vtes_max = 1e-6*(self.bias_factor*self.max_bias-bias_margin)
        if ret['turnover']<acceptable_Vtes_min or ret['turnover']>acceptable_Vtes_max:
            ret['is_good'] = False
            ret['comment'] = 'operation point outside acceptable range'
            return self.assign_filterinfo(TES,ret)

        # do we have both turning points within the bias range?
        # maybe I should delete this filter
        #if fit['turnings within range']>1:
        #    ret['is_good'] = False
        #    ret['comment'] = 'bad I-V profile'
        #    return self.assign_filterinfo(TES,ret)
    
    
    # we only get this far if it's a good I-V
    return self.assign_filterinfo(TES,ret)

def filter_iv_all(self,
                  R1adjust=None,
                  R1_limit=None,
                  residual_limit=None,
                  abs_amplitude_limit=None,
                  rel_amplitude_limit=None,
                  ignore_turnover=None,
                  bias_margin=None,
                  jumplimit=None,
                  fitfunction=None,
                  Vsuper=None,
                  Vnormal=None,
                  istart=None,
                  iend=None,
                  flip=None):
    '''
    find which TES are good
    '''
    if not self.exist_iv_data():
        print('No data!  Please read a file, or run a measurement.')
        return None

    # return a list with the filter info for each TES
    filtersummary=[]

    # assign the R1 adjustment for each TES
    if R1adjust is None:R1adjust=1.0
    if isinstance(R1adjust,float) or isinstance(R1adjust,int):
        R1adjust_vector = R1adjust*np.ones(self.NPIXELS)
    elif len(R1adjust)==self.NPIXELS:
        R1adjust_vector = R1adjust
    else:
        R1adjust_vector = np.ones(self.NPIXELS)
        self.printmsg('WARNING! filter_iv_all():  Inappropriate value for R1adjust: %s' % str(R1adjust),verbosity=2)
        
    # go through each filter.  Jump out and examine the next I-V curve as soon as a bad I-V is found
    for TES_idx in range(self.NPIXELS):
        TES=TES_idx+1
        self.debugmsg('running filter on TES %03i' % TES)
        filterinfo=self.filter_iv(TES,
                                  R1adjust_vector[TES_idx],
                                  R1_limit,
                                  residual_limit,
                                  abs_amplitude_limit,
                                  rel_amplitude_limit,
                                  bias_margin,
                                  ignore_turnover,
                                  jumplimit,
                                  curve_index=None,
                                  fitfunction=fitfunction,
                                  Vsuper=Vsuper,
                                  Vnormal=Vnormal,
                                  istart=istart,
                                  iend=iend,
                                  flip=flip)
        filtersummary.append(filterinfo)
        
    self.filtersummary=filtersummary
    return filtersummary

def save_filter(self):
    '''
    save the filter to a picke file
    '''
    datefmt='%Y%m%dT%H%M%SUTC'
    datestr=self.obsdate.strftime(datefmt)
    picklename=str('QUBIC_TES_ASIC%i_%s.filter.pickle' % (self.asic,datestr))
    h=open(picklename,'wb')
    pickle.dump(self.filtersummary,h)
    h.close()
    return

def read_filter(self):
    '''
    read the filter from a pickle file
    '''
    datefmt = '%Y%m%dT%H%M%SUTC'
    datestr = self.obsdate.strftime(datefmt)
    picklename = str('QUBIC_TES_ASIC%i_%s.filter.pickle' % (self.asic,datestr))
    if not os.path.exists(picklename):
        self.printmsg('No previously saved filter information: %s' % picklename,verbosity=1)
        return None

    self.printmsg('Reading previously saved filter information: %s' % picklename,verbosity=1)
    h = open(picklename,'rb')
    filtersummary = pickle.load(h,encoding='latin1')
    h.close()

    # 2026-12-11 10:43:02 major change:  I-V curves are plotted against Vtes rather than Vbias
    # earlier filterinfo is not compatible

    # 2023-02-23 17:38:55 "flip" was introduced
    # make sure all keys exist, in case the saved file pre-dates changes (for example 'flip')
    for filterinfo in filtersummary:
        if 'fit' not in filterinfo.keys():
            self.printmsg('%s: fit information missing.' % picklename)
            return None
            
        if 'istart' not in filterinfo['fit'].keys():
            self.printmsg('%s: Incompatible I-V filter file.  This was saved before 2026-12-11' % picklename)
            return None
        
        if 'flip' not in filterinfo.keys():
            filterinfo['flip'] = False

            
    self.filtersummary = filtersummary
    return True

def read_ADU_file(self,filename):
    '''
    legacy:  a few files were produced in this format before the FITS file was defined
    '''
    if not os.path.exists(filename):
        print("file not found: ",filename)
        return None

    # try to get date from filename
    self.assign_obsdate(self.read_date_from_filename(filename))

    handle=open(filename,'r')
    raw=handle.read()
    handle.close()
    lines=raw.split('\n')
    nlines=0
    X=[]
    for line in lines:
        if line=='':
            continue
        nlines+=1
        line_list=line.split('\t')
        row=np.empty(len(line_list))
        i=0
        for strval in line_list:
            val=eval(strval)
            row[i]=val
            i+=1
        X.append(row)
        adu=np.array(X)
    self.assign_ADU(adu)
    return adu

def iv_tex_table_entry(self,TES):
    TES_idx=TES_index(TES)
    PIX=tes2pix(TES,self.asic)
    if self.turnover(TES) is None:
        turnover='-'
    else:
        turnover=str('%.2f V' % self.turnover(TES))

    R1=self.R1(TES)
    if R1 is None or R1>10000:
        R1str='-'
    else:
        if abs(R1)<100:
            R1str=str('%.2f $\\Omega$' % R1)
        else:
            R1str=str('%.2e $\\Omega$' % R1)

    comment=self.filtersummary[TES_idx]['comment']
    if comment=='no comment': comment='good'

    if self.transdic is None:
        R300str='--'
        openloop='--'
        cf='--'
    else:
        # self.debugmsg('table lookup for PIX=%i' % PIX)
        entry=self.lookup_TEStable(key='PIX',value=PIX)
        R300=entry['R300']
        if isinstance(R300,float):
            if abs(R300)<10000:
                R300str='%.1f $\\Omega$' % R300
            else:
                R300str='%.2e $\\Omega$' % R300
        else:
            R300str=R300

        openloop=entry['OpenLoop']
        cf=entry['CarbonFibre']

    comment_entry=str('\\comment{%s}' % comment)
    if self.transdic is None:
        rowstr='%3i & %3i & %s & %s & %s' % (TES, PIX, turnover, R1str, comment_entry)
    else:
        rowstr='%3i & %3i & %s & %s & %s & %s & %s & %s' % (TES, PIX, turnover, R1str, R300str, openloop, cf, comment_entry)
    return rowstr

def make_iv_tex_report(self,tableonly=False):
    '''
    make a report in LaTeX.  
    This relies on the data in self.filtersummary.  See self.filter_iv_all() above
    '''
    if not self.exist_iv_data():return None
    
    thumbnailplot=str('TES_IV_array-%s_ASIC%i_%s.png'     % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC')))
    allplot      =str('TES_IV_array-%s_ASIC%i_all_%s.png' % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC')))
    pattern      =str('TES???_IV_array-%s_ASIC%i_%s.png'  % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC')))

    # do the globbing in working directory
    cwd=os.getcwd()
    subdir=self.data_subdir()
    if isinstance(subdir,str):
        workdir='%s/%s' % (self.datadir,subdir)
    else:
        workdir=self.datadir
    os.chdir(workdir) # move to data directory
    iv_plots=glob(pattern)
    os.chdir(cwd) # and return to previous directory

    iv_plots.sort()

    if len(iv_plots)<self.NPIXELS:
        print('WARNING: Did not find all the I-V plots!')

    observer=self.observer.replace('<','$<$').replace('>','$>$')
    
    texfilename = 'TES_IV_array-%s_ASIC%i_%s.tex' % (self.detector_name,self.asic,self.obsdate.strftime('%Y%m%dT%H%M%SUTC'))

    cfibre_ack = 'The carbon fibre measurements are from Sophie Henrot Versill\\a\'e, see \\url{http://qubic.in2p3.fr/wiki/pmwiki.php/TD/P73TestWithACarbonFiberSource}.\\\\\n'
    openloop_ack = 'Results of the open loop test and the room temperature measurements are from Damien Pr\\^ele\\\\\n'
    
    h=open(texfilename,'w')
    h.write('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n')
    h.write('%%%%% WARNING!  Automatically generated file.  Do not edit! %%%%%\n')
    h.write('%%%%% This file could be overwritten                        %%%%%\n')
    h.write(dt.datetime.utcnow().strftime('%%%%%%%%%% File generated %Y-%m-%d %H:%M:%S UTC                %%%%%%%%%%\n'))
    h.write('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n')
    h.write('\\documentclass[a4paper,12pt]{article}\n')
    h.write('\\usepackage{graphicx}\n')
    h.write('\\usepackage{hyperref}\n')
    h.write('\\usepackage{longtable}\n')
    h.write('\\usepackage{setspace}\n')
    h.write('\\newcommand{\\comment}[1]{\n\\begin{minipage}[t]{20ex}\n\\setstretch{0.5}\\flushleft\\noindent\n#1\n\\vspace*{1ex}\n\\end{minipage}}\n')
    h.write('\\newlength{\\openlooplen}\n')
    h.write('\\settowidth{\\openlooplen}{ooop}\n')
    h.write('\\newlength{\\cflen}\n')
    h.write('\\settowidth{\\cflen}{carbon}\n')
    h.write('\\newcommand{\\openloopheading}{\n\\begin{minipage}[t]{\\openlooplen}\nopen\\\\\nloop\n\\end{minipage}\n}\n')
    h.write('\\newcommand{\\cfheading}{\n\\begin{minipage}[t]{\\cflen}\ncarbon\\\\\nfibre\n\\end{minipage}\n}\n')
    
    h.write('\\begin{document}\n')
    h.write('\\begin{center}\n')
    h.write('QUBIC TES Report\\\\\n')
    h.write(self.obsdate.strftime('data from %Y-%m-%d %H:%M UTC\\\\\n'))
    h.write('compiled by %s\\\\\nusing QubicPack: \\url{https://github.com/satorchi/qubicpack}\n' % observer)
    h.write(dt.datetime.utcnow().strftime('this report compiled %Y-%m-%d %H:%M UTC\\\\\n'))
    h.write('\\end{center}\n')

    h.write('\\vspace*{3ex}\n')
    h.write('\\noindent Summary:\n')
    h.write('\\noindent\\begin{itemize}\n')
    h.write('\\item Array %s\n' % self.detector_name)
    h.write('\\item ASIC %i\n' % self.asic)
    if self.temperature is None:
        tempstr='unknown'
    else:
        tempstr=str('%.0f mK' % (1000*self.temperature))
    h.write('\\item TES physical temperature: %s\n' % tempstr)

    h.write('\\item %i pixels are flagged as bad.\n\\item %.1f\\%s of the array is good\n'\
            % ( self.NPIXELS-self.ngood(), 100.0*self.ngood()/self.NPIXELS, '%' ))
    h.write('\\end{itemize}\n')
    
    h.write('\n\\vspace*{3ex}\n\\noindent This document includes the following:\n')
    h.write('\\begin{itemize}\n')
    h.write('\\item Summary Table including turnover points and other parameters for each TES\n')
    h.write('\\item Plot of all the I-V curves, each in its corresponding location in the focal plane\n')
    h.write('\\item Plot of all the good I-V curves on a single plot\n')
    h.write('\\item Plot of each TES I-V curve (%i plots)\n' % self.NPIXELS)
    h.write('\\end{itemize}\n\\clearpage\n')

    ncols=1
    nrows=int(self.NPIXELS/ncols)
    if self.transdic is not None:
        colfmt='|r|r|r|r|r|l|l|l|'
        headline1='\\multicolumn{1}{|c|}{TES} & '\
            '\\multicolumn{1}{|c|}{pix} & '\
            '\\multicolumn{1}{c|}{V$_{\\rm turnover}$} & '\
            '\\multicolumn{1}{c|}{R$_1$} & '\
            '\\multicolumn{1}{c|}{R$_{\\rm 300K}$} & '\
            '\\multicolumn{1}{c|}{\\openloopheading} &'\
            '\\multicolumn{1}{c|}{\\cfheading} &'\
            '\\multicolumn{1}{c|}{comment}'
    else:
        colfmt='|r|r|r|r|l|'
        headline1='\\multicolumn{1}{|c|}{TES} & '\
            '\\multicolumn{1}{|c|}{pix} & '\
            '\\multicolumn{1}{c|}{V$_{\\rm turnover}$} & '\
            '\\multicolumn{1}{c|}{R$_1$} & '\
            '\\multicolumn{1}{c|}{comment}'
        
        
    headline=''
    headline+=headline1
    if ncols>1:
        for j in range(ncols-1):
            colfmt+='|||r|r|'
            headline+=' & '+headline1 
    h.write('\\noindent\\begin{longtable}{%s}\n' % colfmt)
    h.write('\\caption{Summary Table for TES\\\\\n')
    if self.transdic is not None:
        h.write(cfibre_ack)
        h.write(openloop_ack)
    h.write('}\\\\\n\\hline\n')
    h.write(headline+'\\\\ \n')
    h.write('\\hline\\endhead\n')
    h.write('\\hline\\endfoot\n')
    for i in range(nrows):
        for j in range(ncols):
            TES_idx=i+j*nrows
            TES=TES_idx+1
            rowstr=self.iv_tex_table_entry(TES)
            h.write(rowstr)
            if j<ncols-1: h.write(' &')
            else: h.write('\\\\\n')
    h.write('\\hline\n')
    h.write('\\end{longtable}\n\\clearpage\n')


    # make a table of disagreement
    if self.transdic is not None:
        h.write('\\noindent\\begin{longtable}{%s}\n' % colfmt)
        h.write('\\caption{Table of Disagreement\\\\\n')
        h.write(cfibre_ack)
        h.write(openloop_ack)
        h.write('}\\hline\n')
        h.write(headline+'\\\\ \n')
        h.write('\\hline\\endhead\n')
        h.write('\\hline\\endfoot\n')
        for TES_idx in range(self.NPIXELS):
            TES=TES_idx+1
            PIX=tes2pix(TES,self.asic)
            entry=self.lookup_TEStable(key='PIX',value=PIX)

            if entry['CarbonFibre']=='good':
                is_good_CF=True
            else:
                is_good_CF=False

            if entry['OpenLoop']=='good':
                is_good_OL=True
            else:
                is_good_OL=False

            R300=entry['R300']
            is_good_R300=False
            if isinstance(entry['R300'],float):
                if abs(R300)<10000: is_good_R300=True
                
            '''
            if ((self.is_good_iv(TES) and (not is_good_CF
                                           or not is_good_OL
                                           or not is_good_R300))
                or (not self.is_good_iv(TES) and (is_good_CF
                                                  or is_good_OL
                                                  or is_good_R300))):
            '''
            if ((self.is_good_iv(TES) and not is_good_CF)\
                or (not self.is_good_iv(TES) and is_good_CF)):
                
                rowstr=self.iv_tex_table_entry(TES)
                h.write(rowstr)
                h.write('\\\\\n')
                
        h.write('\\hline\n')
        h.write('\\end{longtable}\n\\clearpage\n')
    

    if tableonly:
        h.write('\n\n\\end{document}\n')
        h.close()
        return texfilename

    h.write('\n\\noindent')

    #includefmt = '\n\\includegraphics[width=0.8\\linewidth,natwidth=%i,natheight=%i,clip]{%s}\\\\'
    includefmt = '\n\\includegraphics[width=0.8\\linewidth,clip]{%s}\\\\'
    #img = Image.open(self.output_filename(thumbnailplot))
    #natwidth,natheight = img.size
    #img.close()
    #h.write(includefmt % (natwidth,natheight,thumbnailplot))
    h.write(includefmt % thumbnailplot)

    #img = Image.open(self.output_filename(allplot))
    #natwidth,natheight = img.size
    #img.close()
    #h.write(includefmt % (natwidth,natheight,allplot))
    h.write(includefmt % allplot)
    
    h.write('\n\\clearpage\n\\noindent')
    for png in iv_plots:
        #img = Image.open(self.output_filename(png))
        #natwidth,natheight = img.size
        #img.close()
        #h.write(includefmt % (natwidth,natheight,png))
        h.write(includefmt % png)
    
    h.write('\n\n\\end{document}\n')
    h.close()
    return texfilename


def make_iv_report(self):
    '''
    do all the business to generate the I-V report document
    '''
    if not self.exist_iv_data():return None

    # plot all the I-V in the focal-plane map
    self.plot_iv_focalplane(xwin=False)

    # plot all the good I-V curves on a single plot
    self.plot_iv_all(selection=self.is_good_iv(),xwin=False)

    # plot each I-V curve
    for TES_idx in range(self.NPIXELS):
        self.plot_iv(TES_idx+1,xwin=False)

    # generate the LaTeX file
    texname=self.make_iv_tex_report()
    if not isinstance(texname,str):return None

    # process the LaTeX file a couple of times
    cwd=os.getcwd()
    subdir=self.data_subdir()
    if isinstance(subdir,str):
        workdir='%s/%s' % (self.datadir,subdir)
    else:
        workdir=self.datadir
    os.chdir(workdir) # move to data directory
    cmd='pdflatex %s' % texname
    os.system(cmd)
    os.system(cmd)
    os.chdir(cwd) # and return to previous directory
    pdfname=texname.replace('.tex','.pdf')
    return

def iv2txt(self,TES):
    '''
    extract the I-V data from a given TES to a text file with two columns
    '''
    if not self.exist_iv_data():return None
    
    fname='QUBIC_TES%03i_array-%s_ASIC%i_%.0fmK_IV_%s.txt' % (TES,self.detector_name,self.asic,1000*self.temperature,self.obsdate.strftime('%Y%m%dT%H%M%S'))
    h=open(fname,'w')
    Ites=self.Ites(TES)
    if not isinstance(Ites,np.ndarray):return None
    
    Vtes=self.Vtes(TES)
    for idx in range(len(Ites)):
        h.write('%.6e %.6e\n' % (Vtes[idx],Ites[idx]))
    h.close()
    return fname


###################################################
### helper functions to return info from the filter
###################################################

def filterinfo(self,TES=None):
    '''
    return the filterinfo for a given TES
    '''
    if not self.exist_iv_data():return None

    # if no TES is specified, return the whole list
    if TES is None:
        # if filter has not been run, run it with defaults
        for TES_idx in range(self.NPIXELS):
            f=self.filtersummary[TES_idx]
            if f is None: f=self.filter_iv(TES_idx+1)
        return self.filtersummary

    # if not a valid TES, return None
    if TES<1 or TES>self.NPIXELS:
        print('please enter a valid TES number between 1 and %i.' % self.NPIXELS)
        return None

    # if filter has not been run, run it with defaults
    f=self.filtersummary[TES_index(TES)]
    if f is None: f=self.filter_iv(TES)
    return self.filtersummary[TES_index(TES)]

def assign_filterinfo(self,TES,filterinfo):
    '''
    assign the dictionary of filter info to the filtersummary list
    '''
    self.filtersummary[TES_index(TES)] = filterinfo
    return filterinfo
    
def is_good_iv(self,TES=None):
    '''
    return the judgement about a TES
    if TES is None, return a list of all TES determinations
    '''

    filterinfo=self.filterinfo(TES)
    if filterinfo is None:
        if TES is None:
            return None
        else:
            return False

    if TES is None:
        filtersummary=filterinfo
        is_good=[]
        for finfo in filtersummary:
            is_good.append(finfo['is_good'])
        return is_good
    return filterinfo['is_good']

def good_index(self):
    '''
    return a list of indexes corresponding to the good TES
    '''
    good_index=[]
    for TES_idx in range(self.NPIXELS):
        TES=TES_idx+1
        if self.is_good_iv(TES):good_index.append(TES_idx)
    return good_index
    
def ngood(self):
    '''
    return the number of good TES
    '''    
    ngood=0
    for TES_idx in range(self.NPIXELS):
        TES=TES_idx+1
        if self.is_good_iv(TES):ngood+=1
    return ngood

def turnover(self,TES=None):
    '''
    return the turnover (operation) voltage for the TES
    if TES is None, return a list for all the TES
    '''
    filterinfo = self.filterinfo(TES)
    if filterinfo is None:return None
        
    if TES is None:
        filtersummary = filterinfo
        turnover_list = []
        for finfo in filtersummary:
            turnover_list.append(finfo['fit']['turnover'])
        return np.array(turnover_list)
    return filterinfo['fit']['turnover']

def Iturnover(self,TES=None):
    '''
    return the current at turnover (operation) voltage for the TES
    '''
    filterinfo=self.filterinfo(TES)
    if filterinfo is None:return None
        
    if TES is None:return None
    if 'Iturnover' in filterinfo['fit'].keys():                                  
        return filterinfo['fit']['Iturnover']
    return None

def offset(self,TES=None):
    '''
    return the offset current for the TES
    if TES is None, return a list for all the TES
    '''
    # if no TES is specified, return the whole list
    if TES is None:
        offset_vector = np.zeros(self.NPIXELS,dtype=float)
        # if no offset defined, return 0.0 for each
        for TES_idx in range(self.NPIXELS):
            f = self.filtersummary[TES_idx]
            if (f is not None) and ('offset' in f.keys()):
                offset_vector[TES_idx] = f['offset']
        return offset_vector

    # if not a valid TES, return None
    if TES<1 or TES>self.NPIXELS:
        print('please enter a valid TES number between 1 and %i.' % self.NPIXELS)
        return None

    # if filter has not been run, return 1.0
    f = self.filtersummary[TES_index(TES)]
    if f is not None and 'offset' in f.keys():
        return self.filtersummary[TES_index(TES)]['offset']
    return 0.0

def R1adjust(self,TES=None):
    '''
    return the R1 adjustment if any
    '''
    # if no TES is specified, return the whole list
    if TES is None:
        R1adjust_vector = np.ones(self.NPIXELS)
        # if no R1adjust defined, return 1.0 for each
        for TES_idx in range(self.NPIXELS):
            f = self.filtersummary[TES_idx]
            if (f is not None) and ('R1adjust' in f.keys()):
                R1adjust_vector[TES_idx] = f['R1adjust']
        return R1adjust_vector

    # if not a valid TES, return None
    if TES<1 or TES>self.NPIXELS:
        print('please enter a valid TES number between 1 and %i.' % self.NPIXELS)
        return None

    # if filter has not been run, return 1.0
    f = self.filtersummary[TES_index(TES)]
    if f is not None and 'R1adjust' in f.keys():
        return self.filtersummary[TES_index(TES)]['R1adjust']
    return 1.0


def R1(self,TES=None):
    '''
    return the dynamic normal resistance for the TES
    if TES is None, return a list for all the TES
    '''
    filterinfo = self.filterinfo(TES) # Note that filterinfo() will run the filter if not already done!
    if filterinfo is None:return None
    if TES is None:
        filtersummary=filterinfo
        R1=[]
        for finfo in filtersummary:
            R1.append(finfo['fit']['R1'])
        return np.array(R1)
    return filterinfo['fit']['R1']

def Rn(self,TES=None):
    '''
    this is an alias for R1
    '''
    return self.R1(TES)

def selected_iv_curve(self,TES):
    '''
    return the index end points which selects the I-V cycle of the measurement used in the fit
    '''
    filterinfo=self.filterinfo(TES)
    if filterinfo is None:return None
    
    if 'curve index' in filterinfo['fit'].keys():
        curve_index=filterinfo['fit']['curve index']
    else:
        curve_index=filterinfo['fit']['best curve index']

    npts_curve = filterinfo['fit']['npts_curve']
    istart = filterinfo['fit']['istart'] + curve_index*npts_curve
    iend = istart+npts_curve
    return (istart,iend)

def best_iv_curve(self,TES=None):
    '''
    return the best I-V curve for a TES
    if TES is None, return all best I-V curves
    '''
    filterinfo=self.filterinfo(TES)
    if filterinfo is None:return None
    
    if TES is not None:
        TES_idx = TES_index(TES)
        istart,iend=self.selected_iv_curve(TES)
        Vtes = self.Vtes(TES)[istart:iend]
        Ites = self.Ites(TES)[istart:iend]
        return np.array((Vtes, Ites))

    V_best = []
    I_best = []
    for TES_idx in range(self.NPIXELS):
        TES = TES_idx + 1
        istart,iend=self.selected_iv_curve(TES)
        Vtes = self.Vtes(TES)[istart:iend]
        Ites = self.Ites(TES)[istart:iend]
        V_best.append(Vtes)
        I_best.append(Ites)
        
    return np.array((V_best,I_best))

def Rn_ratio(self,TES):
    '''
    return the ratio of TES resistance to Normal resistance
    '''
    if self.R1(TES) is None:return None

    Rn=self.Vtes(TES)/self.Ites(TES)
    Rn_ratio=100*Rn/self.R1(TES) # percent

    return Rn_ratio

def Pbias(self,TES):
    '''
    find the Pbias at 90% Rn
    '''    
    filterinfo=self.filterinfo(TES)
    if filterinfo is None:return None

    Rn_ratio=self.Rn_ratio(TES)
    if not isinstance(Rn_ratio,np.ndarray):return None

    istart,iend=self.selected_iv_curve(TES)

    Rn_ratio=Rn_ratio[istart:iend]
    Ptes=self.Ptes(TES)
    Ptes=Ptes[istart:iend]
    
    # check that Rn_ratio is increasing
    increasing=np.diff(Rn_ratio).mean()
    if increasing<0:
        Pbias=np.interp(90., np.flip(Rn_ratio,0), np.flip(Ptes,0))
    else:
        Pbias=np.interp(90., Rn_ratio, Ptes)

    return Pbias

