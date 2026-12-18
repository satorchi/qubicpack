#!/usr/bin/env python
'''
$Id: timeline.py
$auth: Steve Torchinsky <satorchi@apc.in2p3.fr>
$created: Tue 17 Oct 2017 19:04:04 CEST
$license: GPLv3 or later, see https://www.gnu.org/licenses/gpl-3.0.txt

          This is free software: you are free to change and
          redistribute it.  There is NO WARRANTY, to the extent
          permitted by law.

utilities for QUBIC TES timeline data
'''
import numpy as np
import sys,os,time
import datetime as dt
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

from .utilities import TES_index, figure_window_title
from .pix2tes import assign_pix2tes,pix2tes,tes2pix
from .plot_fp import plot_fp
from .timestamping_diagnostic import pps2date

from satorchipy.datefunctions import tstamp2dt, utcfromtimestamp

def exist_timeline_data(self):
    '''
    check if we have timeline data
    '''
    if not isinstance(self.tdata,list):
        return False
    if len(self.tdata)==0:
        return False
    if not 'TIMELINE' in self.tdata[0].keys():
        return False
    if not isinstance(self.tdata[0]['TIMELINE'],np.ndarray):
        return False
    return True

def ntimelines(self):
    '''
    return the number of timelines collected
    '''
    if not self.exist_timeline_data():
        return 0
    return len(self.tdata)

def timeline(self,TES,timeline_index=0):
    '''
    return the timeline for a given TES and timeline index

    timeline_index is leftover from the early days when there were multiple timelines per fits file (2017/18)
    '''
    if not self.exist_timeline_data(): return None
    ntimelines = self.ntimelines()
    if timeline_index>=ntimelines:
        self.printmsg('ERROR! timeline index out of range.  Enter an index between 0 and %i' % (ntimelines-1))
        return None
    TES_idx = TES_index(TES)
    if TES_idx is None: return None
    timeline = self.tdata[timeline_index]['TIMELINE'][TES_idx,:]
    return timeline

def timeline_array(self,timeline_index=0):
    '''
    return an array with the timelines for all the TES
    '''
    if not self.exist_timeline_data():return None    
    return self.tdata[timeline_index]['TIMELINE']


def sample_period(self,timeline_index=None):
    '''
    the integration time per sample.  This is in seconds.
    2MHz is the sampling rate of the ASIC
    '''
    if not self.exist_timeline_data():return None

    if timeline_index is None: timeline_index = 0

    if 'NSAMPLES' in self.tdata[timeline_index].keys():
        self.nsamples = self.tdata[timeline_index]['NSAMPLES']

    if self.nsamples is None:
        time_axis = self.timeline_computertime(timeline_index,recursion_prevention=True) # hack
        if time_axis is None:
            self.nsamples = None
        else:
            timeline_npts = len(time_axis)            
            measured_sample_period = (time_axis[-1] - time_axis[0])/(timeline_npts-1)
            self.nsamples = measured_sample_period

    if self.nsamples is None:
        self.printmsg('WARNING!  No value for nsamples.  Assuming nsamples = 100',verbosity=0)
        self.nsamples = 100
            
    npixels = self.NPIXELS_sampled
    if npixels is None: npixels = self.NPIXELS
    period = 1.0 / (2e6 / npixels / self.nsamples)
    return period

def timeline_npts(self):
    '''
    the size of the timeline determined from requested parameters.
    This is the number of points in the timeline vector

    *** NOTE: this method is not used anywhere ******************
    '''
    sample_period=self.sample_period()
    if sample_period is None:return None
    timeline_size = int(np.ceil(self.tinteg / sample_period))
    return timeline_size

def timeline_computertime(self,timeline_index=None,recursion_prevention=False):
    '''
    return the scientific time axis given by the computer date (not the GPS)
    '''
    if self.hk is not None\
       and 'ASIC_SUMS' in self.hk.keys()\
       and 'ComputerDate' in self.hk['ASIC_SUMS'].keys():
        
        timestamps = self.hk['ASIC_SUMS']['ComputerDate']
        if len(timestamps)==0: return None
        return timestamps

    if timeline_index is None: timeline_index = 0    
    if 'DATE-OBS' in self.tdata[timeline_index].keys():
        if recursion_prevention: # hack
            self.printmsg('ERROR! Cannot determine sampling period.')
            return None
                          
        timeline_date = self.tdata[timeline_index]['DATE-OBS']
        if timeline_date is None:
            self.printmsg('ERROR! No Computer Time.',verbosity=0)
            return None
        
        sample_period = self.sample_period(timeline_index)
        if sample_period is None:
            self.printmsg('ERROR! No sampling period.')
            return None

        t0 = timeline_date.timestamp()
        timeline_array = self.tdata[timeline_index]['TIMELINE']
        npts = timeline_array.shape[1]
        timestamps = t0 + sample_period*np.arange(npts,dtype=float)
        return timestamps

    self.printmsg('ERROR! No Computer Time.',verbosity=2)
    return None

def timeline_timeaxis(self,timeline_index=None,axistype='pps',gps_sample_offset=None):
    '''
    the timeline time axis for scientific data (TES)
    This is determined from the sample period and the number of points
    or, possibly given as a list of datetime
    '''
    self.printmsg('DEBUG: call to timeline_timeaxis with axistype=%s' % axistype,verbosity=4)
    
    if not self.exist_timeline_data():return None

    if gps_sample_offset is None:
        self.assign_default_gps_sample_offset()
        gps_sample_offset = self.default_gps_sample_offset
    
    computertime = self.timeline_computertime(timeline_index)
    t0 = computertime[0]

    if timeline_index is None:timeline_index = 0

    timeline_npts = self.tdata[timeline_index]['TIMELINE'].shape[1]    
    sample_period = self.sample_period(timeline_index)
    if sample_period is None:
        time_axis_index = None
        time_axis_default = computertime
        default_descr = "computer time"
    else:
        time_axis_index = sample_period*np.arange(timeline_npts)
        time_axis_default = t0 + time_axis_index
        default_descr = "sample rate with start time given by the initial computer time"
    
    if axistype.lower()=='index':
        return time_axis_index

    if axistype.lower()=='pps':
        if 'ASIC_SUMS' in self.hk.keys():
            pps = self.pps(hk='ASIC_SUMS')
            gps = self.gps(hk='ASIC_SUMS')
            time_axis = pps2date(pps,gps,gps_sample_offset=gps_sample_offset,verbosity=self.verbosity)
            if time_axis is None:
                self.printmsg('ERROR! Using default based on %s' % default_descr,verbosity=2)
                return time_axis_default
            return time_axis
        self.printmsg('ERROR! No PPS data.  Using default based on %s' % default_descr,verbosity=2)
        return time_axis_default

    if axistype.lower()=='computertime':
        time_axis = computertime
        return time_axis

    self.printmsg('timeline_timeaxis returning time axis based on %s.' % default_descr,verbosity=2)
    return time_axis_default

def pointing_timeaxis(self,axis=None):
    '''
    return the time axis for the pointing data
    '''
    if 'TIMESTAMP' in self.pointing_data.keys():
        return self.pointing_data['TIMESTAMP']

    if axis in self.pointing_data.keys() and 'TIMESTAMP' in self.pointing_data[axis].keys():
        return self.pointing_data[axis]['TIMESTAMP']

    if not self.pointing_data['ok']:
        self.printmsg('ERROR! No pointing data, or pointing data incomplete',verbosity=1)
        return None

    self.printmsg('Please specify a pointing axis')
    return None

def timeaxis(self,datatype=None,axistype='pps',asic=None,TES=None,gps_sample_offset=None):
    '''
    wrapper to return the time axis for data.
    the datatypes are the various hk or scientific
    '''

    # first check if we want the pointing time axis
    hktype = self.qubicstudio_hk_truename(datatype)
    if hktype=='POINTING':
        return self.pointing_timeaxis()
    if hktype=='AZ':
        return self.pointing_timeaxis(axis='AZ')
    if hktype=='EL':
        return self.pointing_timeaxis(axis='EL')
    if hktype=='RO':
        return self.pointing_timeaxis(axis='RO')
    if hktype=='TR':
        return self.pointing_timeaxis(axis='TR')
    
    # valid axistypes in order of preference
    valid_axistypes = ['pps','timestamp','index','computertime']
    if axistype.lower() not in valid_axistypes:
        self.printmsg('Invalid axistype request.  Please choose one of: %s' % ', '.join(valid_axistypes))
        return None
    
    datatype = self.qubicstudio_filetype_truename(datatype)
    self.printmsg('timeaxis(): datatype=%s' % datatype,verbosity=3)
    
    
    if datatype is None: datatype = 'ASIC_SUMS'

    if datatype not in self.hk.keys():
        if self.__object_type__=='qubicfp':
            if asic is None:
                args = self.args_ok(TES,asic,asic_only_required=True)
                if args is None:
                    self.printmsg('Please enter a valid ASIC or TES number')
                    return None
                TES,asic = args
            asic_idx = asic - 1
            return self.asic_list[asic_idx].timeaxis(axistype=axistype,datatype=datatype)

        self.printmsg('No data for %s!' % datatype)
        return None

    if datatype=='ASIC_SUMS':
        self.printmsg('DEBUG: calling timeline_timeaxis from timeaxis() with axistype=%s' % axistype,verbosity=4)
        return self.timeline_timeaxis(axistype=axistype)

    # otherwise, return the time axis from one of the housekeeping sections
    tstart = self.hk[datatype]['ComputerDate'][0]
    tend   = self.hk[datatype]['ComputerDate'][-1]
    span = tend - tstart
    npts = len(self.hk[datatype]['ComputerDate'])
    tindex = (span/npts)*np.arange(npts)
    
    t_default = self.hk[datatype]['ComputerDate']
    t_default_str = 'computer time'

    tstamp = None
    if 'RaspberryDate' in self.hk[datatype].keys():
        tstamp_key = 'RaspberryDate'
    else:
        tstamp_key = 'timestamp'
    
    if tstamp_key in self.hk[datatype].keys():
        tstamp = self.hk[datatype][tstamp_key]
        t_default = tstamp
        t_default_str = 'timestamp'

    if axistype.lower()=='timestamp':
        if 'timestamp' not in self.hk[datatype].keys():
            self.printmsg('No timestamp.  Using %s instead' % t_default_str)
            return t_default            
        return tstamp

    if axistype.lower()=='index':
        return tindex

    if axistype.lower()=='computertime':
        return self.hk[datatype]['ComputerDate']

    # the only remaining option is pps
    pps = self.pps(hk=datatype)
    if pps is None:
        self.printmsg('No PPS.  Using %s instead' % t_default_str)
        return t_default
    if pps.max() == 0:
        self.printmsg('PPS is zero.  Using %s instead' % t_default_str)
        return t_default

    gps = self.gps(hk=datatype)
    if gps is None:
        self.printmsg('No GPS.  Using %s instead' % t_default_str)
        return t_default
    
    if gps.max() == 0.0:
        self.printmsg('GPS is zero.  Using %s instead' % t_default_str)
        return t_default

    pps_time = pps2date(pps,gps,gps_sample_offset=gps_sample_offset,verbosity=self.verbosity)
    if pps_time is None:
        self.printmsg('Could not get timeaxis from PPS/GPS.  Using %s instead' % t_default_str)
        return t_default

    return pps_time
    


def plot_timeline(self,TES,timeline_index=None,fit=False,ipeak0=None,ipeak1=None,plot_bias=True,xwin=True,timeaxis='pps',ax=None,fontsize=12):
    '''
    plot the timeline
    '''
    if not self.exist_timeline_data():
        self.printmsg('ERROR! No timeline data.')
        return None

    if timeline_index is None:
        # by default, plot the first one.  For QubicStudio files, there is only one timeline
        timeline_index=0

    ntimelines=self.ntimelines()
    if timeline_index>=ntimelines:
        self.printmsg('Please enter a timeline between 0 and %i' % (ntimelines-1))
        return None

    tdata = self.tdata[timeline_index]
    keys = tdata.keys()
    
    warning_str = ''
    if 'WARNING' in keys and tdata['WARNING']:
        warning_str = '\n'.join(tdata['WARNING'])

    if 'R_FEEDBK' in keys:
        self.Rfeedback = tdata['R_FEEDBK']
        
    if 'NSAMPLES' in keys:
        self.nsamples = tdata['NSAMPLES']
        
    if 'DATE-OBS' in keys:
        timeline_date=tdata['DATE-OBS']
    else:
        timeline_date=self.obsdate

    if 'BEG-OBS' in keys:
        timeline_start=tdata['BEG-OBS']
    else:
        timeline_start=timeline_date

    if 'BIAS_MIN' in keys:
        self.min_bias=tdata['BIAS_MIN']
    if 'BIAS_MAX' in keys:
        self.max_bias=tdata['BIAS_MAX']

    ttl=str('QUBIC TES#%3i: %s' % (TES,self.dataset_name))

    if 'TES_TEMP' in keys and tdata['TES_TEMP'] is not None:
        tempstr='%.0f mK' % (1000*tdata['TES_TEMP'])
    else:
        if self.temperature is None:
            tempstr='unknown'
        else:
            tempstr=str('%.0f mK' % (1000*self.temperature))

    fbstr = ''
    if 'R_FEEDBK' in keys:
        if tdata['R_HEATER']==1:
            onoff = 'ON'
        else:
            onoff = 'OFF'
        fbstr = ', Feedback Relay: %.0fk$\Omega$, Heater %s' % (tdata['R_FEEDBK']*1e-3,onoff)
        
    subttl=str('Array %s, ASIC #%i, Pixel #%i, Temperature %s%s' %
               (self.detector_name,self.asic,tes2pix(TES,self.asic),tempstr,fbstr))
                                
    if xwin: plt.ion()
    else: plt.ioff()

    if ax is None:
        newplot = True
        fig=plt.figure()
        figure_window_title(fig,ttl) 
        ax=plt.gca()
    else:
        newplot = False
        
    ax.set_xlabel('date UT',fontsize=fontsize)
    ax.set_ylabel('TES response  /  Arbitrary Data Units',fontsize=fontsize)
    ax.tick_params(axis='both',labelsize=fontsize)
    if warning_str:
        boxprops = {}
        boxprops['alpha'] = 0.4
        boxprops['color'] = 'red'
        boxprops['boxstyle'] = 'round'
        ax.text(0.5,0.5,warning_str,ha='center',va='center',fontsize=2*fontsize,transform=ax.transAxes,bbox=boxprops)

    
    TES_idx=TES_index(TES)
    timeline=self.timeline(TES,timeline_index)
    timeline_npts=len(timeline)
    
    self.debugmsg('DEBUG: calling timeline_timeaxis from plot_timeline() with axistype=%s' % timeaxis)
    time_axis = self.timeline_timeaxis(timeline_index,axistype=timeaxis)
    # plot date instead of timestamp
    time_axis_date = tstamp2dt(time_axis)
        
    fitparms = None
    if plot_bias and self.timeline_vbias is None:
        plot_bias = False
    if plot_bias:
        if fit:
            fitparms = self.fit_timeline(TES,timeline_index,ipeak0,ipeak1)        

        ipeak0 = 0
        ipeak1 = timeline_npts-1
        peak0 = time_axis[ipeak0]
        peak1 = time_axis[ipeak1]
        ysine = None
        peak0_date = time_axis_date[ipeak0]
        peak1_date = time_axis_date[ipeak1]

    if newplot:
        fig.suptitle(ttl+'\n'+subttl,fontsize=fontsize)
    else:
        ax.text(0.5,1.0,ttl+'\n'+subttl,va='bottom',ha='center',fontsize=fontsize,transform=ax.transAxes)

    
    curve1=ax.plot(time_axis_date,timeline,label='ASIC %i TES %i' % (self.asic,TES),color='blue')

    ymax=np.nanmax(timeline)
    if np.isnan(ymax):
        ymax = 1.0
    ymin=np.nanmin(timeline)
    if np.isnan(ymin):
        ymin = 1.0
    yrange=ymax-ymin
    if np.isnan(yrange) or yrange==0:
        yrange = 0.1
    yminmax=(ymin-0.02*yrange,ymax+0.02*yrange)
    ax.set_ylim(yminmax)
    
    if plot_bias:
        if fitparms is None:
            ax_bias = ax.twinx()
            ax_bias.set_ylabel('Bias / V',rotation=270,va='bottom',fontsize=fontsize)
            if self.min_bias==self.max_bias:
                ax_bias.set_ylim([self.min_bias-1,self.max_bias+1])
            else:
                ax_bias.set_ylim([self.min_bias,self.max_bias])
            ax_bias.tick_params(axis='both',labelsize=fontsize)
            curve2_ax = ax_bias
            ax.plot([peak0_date,peak0_date],yminmax,color='red',label='sine curve first peak')
            ax.plot([peak1_date,peak1_date],yminmax,color='red',label='sine curve second peak')
        else:
            curve2_ax = ax
        lbl = 'V$_\\mathrm{bias}$'
        curve2 = curve2_ax.plot(time_axis_date,self.timeline_vbias,label=lbl,color='green')
        curves = curve1+curve2
    else:
        curves = curve1

    labs = [l.get_label() for l in curves]
    ax.legend(curves, labs, loc='upper right',fontsize=fontsize)

    pngname = 'TES%03i_array-%s_ASIC%i_timeline_%s.png' % (TES,self.detector_name,self.asic,timeline_start.strftime('%Y%m%dT%H%M%SUTC'))
    if newplot and isinstance(pngname,str):
        plt.savefig(pngname,format='png',dpi=100,bbox_inches='tight')
    if xwin:plt.show()
    else: plt.close('all')

    retval = {}
    retval['fitparms'] = fitparms
    retval['ax'] = ax
    retval['curves'] = curves
    retval['plotname'] = pngname
    return retval


def plot_timeline_focalplane(self,
                             timeline_index=None,
                             xwin=True,
                             imin=None,
                             imax=None,
                             tmin=None,
                             tmax=None,
                             lutmin=None,
                             lutmax=None):
    '''
    plot the timeline curves in thumbnails mapped to the physical location of each detector
    '''
    TES2PIX = assign_pix2tes(self.obsdate)
    
    if not self.exist_timeline_data():return None
    ntimelines=self.ntimelines()
    
    if timeline_index is None:
        # by default, plot the first one.
        timeline_index=0
    
    if timeline_index>=ntimelines:
        self.printmsg('Please enter a timeline between 0 and %i' % (ntimelines-1))
        return None

    tdata = self.tdata[timeline_index]
    keys = tdata.keys()    
    timeline_npts = tdata['TIMELINE'].shape[1]
    if lutmax is None:
        lutmax = tdata['TIMELINE'].max() - tdata['TIMELINE'].min()
    if lutmin is None:
        lutmin = 0.0
    

    if 'DATE-OBS' in keys:
        timeline_date=tdata['DATE-OBS']
    else:
        timeline_date=self.obsdate

    if 'BEG-OBS' in keys:
        timeline_start=tdata['BEG-OBS']
    else:
        timeline_start=timeline_date

    ttl=str('QUBIC Timeline curves (%s)' % (timeline_start.strftime('%Y-%b-%d %H:%M UTC')))

    if 'TES_TEMP' in keys:
        tempstr='%.0f mK' % (1000*tdata['TES_TEMP'])
    else:
        if self.temperature is None:
            tempstr='unknown'
        else:
            tempstr=str('%.0f mK' % (1000*self.temperature))
    subttl=str('Array %s, ASIC #%i, T$_\\mathrm{bath}$=%s' % (self.detector_name,self.asic,tempstr))

    # use the plot_fp algorithm to plot the focal plane
    asic_key = 'ASIC%i' % self.asic
    args = {}
    args['title'] = ttl
    args['subtitle'] = subttl
    
    pngname=str('QUBIC_Array-%s_ASIC%i_timeline_%s.png' % (self.detector_name,self.asic,timeline_start.strftime('%Y%m%dT%H%M%SUTC')))
    pngname_fullpath=self.output_filename(pngname)
    args['pngname'] = pngname_fullpath


    # plot subsection of timeline
    tlim=[0,timeline_npts]
    if tmin is None:
        tlim[0] = 0
    else:
        tlim[0] = tmin
    if tmax is None:
        tlim[1] = timeline_npts
    else:
        tlim[1] = tmax    
    args[asic_key] = self.timeline_array(timeline_index=timeline_index)[:,tlim[0]:tlim[1]]

    plot_fp(args)

    return args


def model_timeline(self,t,period,phaseshift,offset,amplitude):
    '''
    a sine function to fit to the timeline data
    '''
    ysine=offset + amplitude*np.sin( 2*np.pi * (t/period + phaseshift) )
    return ysine
    
def fit_timeline(self,TES,timeline_index=None,ipeak0=None,ipeak1=None,timeaxis='pps'):
    '''
    fit the timeline to a sine curve
    '''
    # return a dictionary
    fit={}
    fit['TES']=TES
    fit['DET_NAME']=self.detector_name
    fit['ASIC']=self.asic
    
    if timeline_index is None:timeline_index=0    
    ntimelines=self.ntimelines()
    if timeline_index>=ntimelines:
        self.printmsg('Please enter a timeline between 0 and %i' % (ntimelines-1))
        return None
    fit['timeline_index']=timeline_index
    fit['date']=self.tdata[timeline_index]['DATE-OBS']
    fit['Tbath']=self.tdata[timeline_index]['TES_TEMP']
    
    TES_idx=TES_index(TES)
    timeline=self.timeline(TES,timeline_index)
    current=self.ADU2I(timeline)
    timeline_npts=len(timeline)

    self.printmsg('DEBUG: calling timeline_timeaxis from fit_timeline() with axistype=%s' % timeaxis,verbosity=4)
    time_axis=self.timeline_timeaxis(timeline_index,axistype=timeaxis)

    # first guess;  use the peak search algorithm
    biasmod = self.determine_bias_modulation(TES,timeline_index,timeaxis=timeaxis)
    if biasmod is None:
        self.printmsg('ERROR! Could not determine bias modulation.',verbosity=2)
        return None
    fit['ipeak0'] = biasmod['ipeak0']
    fit['ipeak1'] = biasmod['ipeak1']
    fit['peak0'] = biasmod['peak0']
    fit['peak1'] = biasmod['peak1']
    self.timeline_conversion['ipeak0']=ipeak0 #MP
    self.timeline_conversion['ipeak1']=ipeak1 #MP
    self.timeline_conversion['peak0']=peak0 #MP
    self.timeline_conversion['peak1']=peak1 #MP

    peak0 = biasmod['peak0']
    peak1 = biasmod['peak1']
    period = peak1-peak0
    amplitude = 0.5*(max(current)-min(current))
    offset = min(current)+amplitude
    phaseshift = peak0/period
    
    p0=[period,phaseshift,offset,amplitude]

    try:
        popt,pcov=curve_fit(self.model_timeline,time_axis,current,p0=p0)
    except:
        fit['period'] = None
        fit['phaseshift'] = None
        fit['offset'] = None
        fit['amplitude'] = None
        fit['R amplitude'] = None
        return fit

        
    period,phaseshift,offset,amplitude=popt
    fit['period']=period
    fit['phaseshift']=phaseshift
    fit['offset']=offset
    fit['amplitude']=amplitude # this is in microAmps

    Vtes=self.Rshunt*( (self.max_bias*self.bias_factor)/self.Rbias - 1e-6*abs(amplitude) )    
    fit['R amplitude']=abs(Vtes/amplitude)
    return fit
