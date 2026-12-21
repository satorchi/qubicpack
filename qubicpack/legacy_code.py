'''
$Id: legacy_code.py
$auth: Steve Torchinsky <satorchi@apc.in2p3.fr>
$created: Fri 18 Dec 2026 11:28:10 CET
$license: GPLv3 or later, see https://www.gnu.org/licenses/gpl-3.0.txt

          This is free software: you are free to change and
          redistribute it.  There is NO WARRANTY, to the extent
          permitted by law.


This is legacy code from qubicpack, mostly related to data from 2017/18
'''

def timeline2adu(self,TES=None,ipeak0=None,ipeak1=None,timeline_index=0,shift=0.0,timeaxis='pps'):
    '''
    LEGACY: for qubicasic object (originally qubicpack)
    
    transfer timeline data with I-V curves to the ADU matrix 
    this is done so that we can directly use all the I-V methods

    NOTE:  this is legacy stuff from data taken at APC before QubicStudio
    '''
    self.printmsg('DEBUG: timeline2adu() for ASIC %i' % self.asic,verbosity=4)
    if not self.exist_timeline_data():return None
    ntimelines=self.ntimelines()
    if timeline_index>=ntimelines:
        self.printmsg('Please enter a timeline between 0 and %i' % (ntimelines-1))
        return None

    biasmod = self.determine_bias_modulation(TES,timeline_index,timeaxis=timeaxis)
    ip0 = biasmod['ipeak0']
    ip1 = biasmod['ipeak1']
    peak0 = biasmod['peak0']
    peak1 = biasmod['peak1']
    
    if not isinstance(ipeak0,int):ipeak0=ip0
    if not isinstance(ipeak1,int):ipeak1=ip1
    self.debugmsg('timeline2adu: ipeak0=%i' % ipeak0)
    self.debugmsg('timeline2adu: ipeak1=%i' % ipeak1)
    self.timeline_conversion['ipeak0'] = ipeak0
    self.timeline_conversion['ipeak1'] = ipeak1
    self.timeline_conversion['TES'] = TES
    self.timeline_conversion['timeline_index'] = timeline_index
    self.timeline_conversion['shift'] = shift
    
    self.printmsg('DEBUG: calling timeline_timeaxis from timeline2adu() with axistype=%s' % timeaxis,verbosity=4)
    time_axis = self.timeline_timeaxis(timeline_index,axistype=timeaxis)
    peak0 = time_axis[ipeak0]
    if ipeak1<len(time_axis):
        peak1 = time_axis[ipeak1]
    self.timeline_conversion['peak0'] = peak0
    self.timeline_conversion['peak1'] = peak1
    bias_period=peak1-peak0
    self.timeline_conversion['bias_period']=bias_period


    # find the number of bias cycles (one cycle is back to the original Vbias)
    # one full bias_period is a return to the same bias voltage, so one period is 1 cycle
    if bias_period==0.0:
        ncycles = 0
    else:
        #ncycles = int( (peak1 - peak0)/bias_period )
        ncycles = int( (time_axis[-1] - time_axis[0])/bias_period )
    if ncycles==0:
        # it's not down/up
        self.nbiascycles = 1
        self.cycle_vbias = False
    else:
        self.nbiascycles = ncycles
        self.cycle_vbias = True    


    if (self.max_bias is None) or (self.min_bias is None):
        self.printmsg('No Bias Voltage information.',verbosity=2)
        return False
    
    amplitude = 0.5*(self.max_bias-self.min_bias)
    offset = self.min_bias+amplitude

    # if bias phase was saved by QubicStudio then we use the vbias calculated by bias_phase()
    biasphase = self.bias_phase()
    if biasphase is None:
        # the last term is if we're applying a shift in terms of period
        ysine = offset+amplitude*np.sin((time_axis-peak0)*2*np.pi/bias_period + 0.5*np.pi + shift*2*np.pi)
        self.printmsg('DEBUG: timeline2adu() : setting vbias to derived sine curve',verbosity=4)
        self.vbias = ysine[ipeak0:ipeak1]
    else:
        self.printmsg('DEBUG: timeline2adu() : setting vbias to subset between peaks',verbosity=4)
        self.vbias = self.timeline_vbias[ipeak0:ipeak1]
        
        
    self.min_bias = np.nanmin(self.vbias)
    self.max_bias = np.nanmax(self.vbias)

    tdata = self.tdata[timeline_index]
    keys = tdata.keys()
    if 'BEG-OBS' in keys:
        self.obsdate=tdata['BEG-OBS']
    else:
        self.obsdate=tdata['DATE-OBS']
    if 'TES_TEMP' in keys:
        self.temperature=tdata['TES_TEMP']
    else:
        self.temperature=None

    if 'R_FEEDBK' in keys:
        self.Rfeedback = tdata['R_FEEDBK']
        
    if 'NSAMPLES' in keys:
        self.nsamples = tdata['NSAMPLES']
        
        
    npts=len(self.vbias)
    self.adu=np.empty((self.NPIXELS,npts))
    for idx in range(self.NPIXELS):
        TES = idx+1
        self.adu[idx,:]=self.timeline(TES,timeline_index)[ipeak0:ipeak1]
        

    return True

def legacy_from_plot_timeline():
    '''
    LEGACY CODE that was in plot_timeline()
    removed: 2026-12-18 11:34:32

    not necessary because self.timeline_vbias is defined during the reading of the dataset
    '''
    if plot_bias:
        biasphase = self.bias_phase()        

        #### LEGACY: This was for data 2017/18 ###########################################################
        #### timeline_conversion is never None.  It is initialized at the creation of the qubicasic object.
        if self.timeline_conversion is None: 
            self.timeline2adu(TES=TES,timeline_index=timeline_index,timeaxis=timeaxis)
        ##################################################################################################

        if self.timeline_conversion is None or self.min_bias is None or self.max_bias is None or 'ipeak0' not in :
            plot_bias = False
        else:    
            ipeak0 = self.timeline_conversion['ipeak0']
            ipeak1 = self.timeline_conversion['ipeak1']
            peak0 = self.timeline_conversion['peak0']
            peak1 = self.timeline_conversion['peak1']
            shift = self.timeline_conversion['shift']
        if ipeak0 is None or ipeak1 is None:
            plot_bias = False

        if biasphase is not None:
            self.printmsg('DEBUG: taking ysine from QubicStudio FITS file',verbosity=4)
            ysine = self.timeline_vbias
            sinelabel = 'V$_\\mathrm{bias}$ from QubicStudio FITS file'
        elif fitparms is None:
            self.printmsg('DEBUG: taking ysine from peak to peak',verbosity=4)
            bias_period = peak1-peak0
            amplitude = 0.5*(self.max_bias-self.min_bias)
            offset = self.min_bias+amplitude
            sinelabel = 'sine curve period=%.2f seconds\npeaks determined from TES %i' % (bias_period,self.timeline_conversion['TES'])
            ysine = offset+amplitude*np.sin((time_axis-peak0)*2*np.pi/bias_period + 0.5*np.pi + shift*2*np.pi)
        else:
            self.printmsg('DEBUG: taking ysine from timeline fit to sine curve',verbosity=4)
            bias_period = fitparms['period']
            amplitude = fitparms['amplitude']
            offset = fitparms['offset']
            shift = fitparms['phaseshift']
            if bias_period is not None and amplitude is not None:
                sinelabel = 'best fit sine curve: period=%.2f seconds, amplitude=%.2f $\\mu$A' % (bias_period,amplitude)
                ysine = self.model_timeline(time_axis,bias_period,shift,offset,amplitude)
    if ysine is None: plot_bias = False

    if plot_bias:
        self.printmsg('DEBUG: plotting sine curve for bias: len(time_axis)=%i, len(ysine)=%i'
                      % (len(time_axis),len(ysine)),verbosity=4)
    
    return

def adjusted_iv(self,TES):
    '''
    return the adjusted I-V curve
    NOTE: legacy naming.  This was originally part of the iv analysis
    '''
    self.printmsg('DEPRECATED! Do not run adjusted_iv().  Run assign_physical_units().',verbosity=0)
    return None
    
    # offset = self.offset(TES)
    # R1adjust = self.R1adjust(TES)
    finfo = self.filterinfo(TES)
    if finfo is None:
        flip = None
    else:
        flip = finfo['flip']
    self.assign_physical_units(flip=flip)
    Iadjusted = self.timeline_Ites[TES_index(TES),:]
    return Iadjusted


        
    
    
