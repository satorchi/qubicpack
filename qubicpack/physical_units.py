'''
$Id: physical_units.py
$auth: Steve Torchinsky <satorchi@apc.in2p3.fr>
$created: Mon 14 Dec 2026 14:52:21 CET
$license: GPLv3 or later, see https://www.gnu.org/licenses/gpl-3.0.txt

          This is free software: you are free to change and
          redistribute it.  There is NO WARRANTY, to the extent
          permitted by law.

qubicasic methods
conversion to physical units
These functions were originally in iv.py and timeline.py and tools.py
'''
import numpy as np
import matplotlib.mlab as mlab
from .utilities import TES_index

def ADU2I(self,ADU, offset=None, R1adjust=None,asic=None, flip=None):
    ''' 
    This is the magic formula to convert the measured output of the TES to current
    the voltage (ADU) returned by the TES is converted to a current in Amps        
    '''
    if self.__object_type__=='qubicfp':
        Rfb = self.Rfeedback(asic)
        if Rfb is None: return None
    else:
        Rfb = self.Rfeedback
    
    q_ADC = 20./(2**16-1)
    G_FLL = (10.4 / 0.2) * Rfb

    # since QubicStudio 3.5 (2019-01-29), and perhaps before, the masking is taken into account by QubicStudio
    # n_masked=self.n_masked()
    # I = 1e6 * (ADU / 2**7) * (q_ADC/G_FLL) * (self.nsamples - n_masked) * R1adjust

    # return in Amps not microAmps
    # I = (1e6 / 2**7 * q_ADC/G_FLL * R1adjust) * ADU
    I = (ADU/2**7) * q_ADC/G_FLL

    ### NOTE: for flipping, R1adjust and offset, it does not work if they are not scalars.  See assign_physical_units below
    if flip is not None and flip:
        I = -I
    if R1adjust is not None:
         I *= R1adjust         
    if offset is not None:
        I += offset
    return I

def Vbias2Vtes(self,Vbias,Ites):
    '''
    return the Vtes for a given bias voltage.
    the current must also be given
    '''
    Vtes = self.Rshunt*(Vbias/self.Rbias-Ites)
    return Vtes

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


####### wrappers to return values from the physical units timeline array
def Ites(self,TES,flip=None):
    '''
    return the TES current in Amps (not in microAmps)
    '''
    TESidx = TES - 1
    if flip is not None:
        Ites_ADU = self.timeline(TES)
        Ites = self.ADU2I(Ites_ADU,flip=flip)
    else:
        Ites = self.timeline_Ites[TESidx,:]
    return Ites

def Vtes(self,TES,flip=None):
    '''
    return the Vtes
    '''
    TESidx = TES - 1
    if flip is not None:
        Ites = self.Ites(TES,flip=flip)
        Vtes = self.Vbias2Vtes(self.timeline_vbias,Ites)
    else:
        Vtes = self.timeline_Vtes[TESidx]
    return Vtes

def Ptes(self,TES,flip=None):
    '''
    return the power on the TES as a function of bias
    '''
    Ptes = self.Vtes(TES,flip=flip)*self.Ites(TES,flip=flip)
    return Ptes
####################################################################################

def flip_factor(self,TES=None):
    '''
    return +/- 1, for not flipping or flipping the ADU
    the default is defined in assign_variables()
    '''
    # if no TES is specified, return the whole list
    if TES is None:
        flip_vector = self.timeline_conversion['flip ADU']
        # if no flip defined, return the default (see assign_variables)
        for TES_idx in range(self.NPIXELS):
            f = self.filtersummary[TES_idx]
            if (f is not None) and ('flip' in f.keys()):
                if f['flip']:
                    flip_val = -1
                else:
                    flip_val = 1
                flip_vector[TES_idx] = flip_val
        return flip_vector

    # if not a valid TES, return None
    if TES<1 or TES>self.NPIXELS:
        print('please enter a valid TES number between 1 and %i.' % self.NPIXELS)
        return None

    # if filter has not been run, return the default
    TES_idx = TES_index(TES)
    f = self.filtersummary[TES_idx]
    if (f is not None) and ('flip' in f.keys()):
        if f['flip']:
            flip_val = -1
        else:
            flip_val = 1
        return flip_val
    return self.timeline_conversion['flip ADU'][TESidx]

def assign_physical_units(self,use_iv_filter=False):
    '''
    assign Ptes, Ites, and Vtes in physical units (Watts, Amps, Volts)

    by default, we do not adjust the Ites with the offset and R1adjust
    we do flip, according to what is in timeline_conversion['flip ADU'] which is a +/- 1 for each TES
    '''
    # if self.timeline_Ptes is not None and self.timeline_Ites is not None and self.timeline_Vtes is not None:
    #     self.debugmsg('assign_physical_units(): already done.  returning.')
    #     return True

    if use_iv_filter:
        # Note that filterinfo() will run the filter if not already done!
        finfo = self.filterinfo()
        if finfo is None:
            self.printmsg('WARNING! assign_physical_units():  requested use of I-V filter, but there is none.',verbosity=0)
            use_iv_filter = False

    # whether or not we use the IV filter
    # we use the default for flipping if not determined by the I-V filter (see: assign_variables.py)
    # default offset=0
    # default R1adjust=1
    self.timeline_conversion['use_iv_filter'] = use_iv_filter
    if use_iv_filter:        
        offset_vector = self.offset()
        R1adjust_vector = self.R1adjust()
        flip_vector = self.flip_factor()
    else:
        offset_vector = np.zeros(self.NPIXELS,dtype=int)
        R1adjust_vector = np.ones(self.NPIXELS,dtype=int)
        flip_vector = self.timeline_conversion['flip ADU']

    self.debugmsg('assign_physical_units()')
    ADU = self.timeline_array()
    ADU_flipped = (ADU.transpose() * flip_vector).transpose()
    ADU_adjusted = (ADU_flipped.transpose() * R1adjust_vector).transpose()
    self.timeline_Ites = self.ADU2I(ADU_adjusted,flip=None,R1adjust=None,offset=None) # do not reflip, readjust, or offset
    for row_idx in range(self.timeline_Ites.shape[0]):
        self.timeline_Ites[row_idx] += offset_vector[row_idx]
    self.timeline_Vtes = self.Vbias2Vtes(self.timeline_vbias,self.timeline_Ites)
    self.timeline_Ptes = self.timeline_Ites*self.timeline_Vtes
    self.debugmsg('assign_physical_units(): finished')
    return True

def determine_bias_modulation_by_peaksearch(bias_phase):
    '''
    determine the modulation using peak search
    NOTE: this is not a class method
    '''
    #print('*** DEBUG *** calling determine_bias_modulation_by_peaksearch')
    retval = {'ok': True}
    imin = np.argmin(bias_phase)
    imax = np.argmax(bias_phase)
    iperiod = 2*abs(imax-imin)
    if imin==imax:
        imin = 0
        imax = len(bias_phase) - 1
        iperiod = imax - imin
    ipeak0 = min([imin,imax])
    ipeak1 = ipeak0 + iperiod
    retval['ipeak0'] = ipeak0
    retval['ipeak1'] = ipeak1
    retval['iperiod'] = iperiod
    return retval
        

def determine_bias_modulation_by_powerspectrum(bias_phase):
    '''
    determine the modulation using power spectrum analysis
    NOTE: this is not a class method
    '''
    #print('*** DEBUG *** calling determine_bias_modulation_by_powerspectrum')
    retval = {'ok': True}
    
    bin_npts = len(bias_phase)//4
    PSD, freqs = mlab.psd(bias_phase,Fs = 1,NFFT = bin_npts,window=mlab.window_hanning,detrend='mean')
    ifreq = np.argmax(PSD)
    iperiod = int(1/freqs[ifreq])
    
    istart = np.argmax(bias_phase)
    iend = istart + iperiod
    if iend>=len(bias_phase):
        iend = np.argmax(bias_phase)
        istart = iend - iperiod
        
    retval['ipeak0'] = istart
    retval['ipeak1'] = iend
    retval['iperiod'] = iperiod

    return retval

def determine_bias_modulation(self,TES=None,timeline_index=None,timeaxis='pps'):
    '''
    determine the modulation of the bias voltage
    It should be close to the "bias_frequency" which is actually the period.
    '''
    if not self.exist_timeline_data():return None
    if not isinstance(timeline_index,int):timeline_index=0
    ntimelines = self.ntimelines()
    if timeline_index>=ntimelines:
        self.printmsg('Please enter a timeline between 0 and %i' % (ntimelines-1))
        return None

    retval = {}
    retval['TES'] = TES
    retval['timeline_index'] = timeline_index
    retval['timeaxis'] = timeaxis

    # required elsewhere
    timeline_conversion_keys = ['iperiod','ipeak0','ipeak1','peak0','peak1','shift']
    retval['shift'] = 0.0
    
    timeline_npts = len(timeaxis)

    sample_period = self.sample_period(timeline_index)
    self.printmsg('DEBUG: calling timeline_timeaxis from determine_bias_modulation() with axistype=%s' % timeaxis, verbosity=4)
    time_axis = self.timeline_timeaxis(timeline_index,axistype=timeaxis)
    measured_sample_period = (time_axis[-1] - time_axis[0])/(timeline_npts-1)
    retval['measured_sample_period'] = measured_sample_period
    if sample_period is None:
        sample_period = measured_sample_period

    # use the bias_phase if it exists
    bias_phase = self.bias_phase()
    if bias_phase is not None:
        # determine bias modulation parameters
        self.printmsg('getting bias modulation',verbosity=2)
        phase_info = determine_bias_modulation_by_powerspectrum(bias_phase)
        # now do the peak search method with a limited length of the bias_phase array
        # because the powerspectrum doesn't get it right?
        ipeak0 = phase_info['ipeak0']
        iend = phase_info['ipeak1']
        phase_info_peaksearch = determine_bias_modulation_by_peaksearch(bias_phase[ipeak0:iend])
        iperiod = phase_info_peaksearch['iperiod']
        ipeak1 = ipeak0 + iperiod
        phase_info['iperiod'] = iperiod
        phase_info['ipeak1'] = ipeak1
        for key in phase_info.keys(): retval[key] = phase_info[key]

        # for I-V curves, there is one for the scan-up and one for the scan-down        
        ncurves = 2*len(bias_phase)//iperiod
        ncycles = len(bias_phase)//iperiod
        retval['ncurves'] = ncurves
        retval['npts_curve'] = iperiod//2        
        
        peak0 = time_axis[ipeak0]
        if ipeak1>=timeline_npts:
            peak1 = peak0 + iperiod*measured_sample_period
        else:
            peak1 = time_axis[ipeak1]
        self.bias_period = phase_info['iperiod']
        retval['peak0'] = peak0
        retval['peak1'] = peak1

        if ncycles==0:
            # it's not down/up
            self.nbiascycles = 1
            self.cycle_vbias = False
        else:
            self.nbiascycles = ncycles
            self.cycle_vbias = True

        for key in timeline_conversion_keys:
            self.timeline_conversion[key] = retval[key]
            
        return retval
        

    # the so-called frequency of the bias modulation is, in fact, the period
    # In QubicStudio the selection of bias_frequency=99 changes the significance from frequency to period (confusing)
    if self.bias_frequency is None:
        period_firstguess = 92. # based on experience
    else:
        period_firstguess = self.bias_frequency
        
    bias_period_npts = int(period_firstguess/sample_period) # should we be using measured_sample_period here?
    self.debugmsg('determine_bias_modulation(): period npts = %i' % bias_period_npts)
        
    # skip the first few seconds which are often noisy
    skip=int(3.0/sample_period)
    self.debugmsg('looking for peaks in I-V timeline.  Skipping the first %i points.' % skip)
    peak0_range=(skip,skip+bias_period_npts)
    peak1_range_end=skip+2*bias_period_npts
    if peak1_range_end>=timeline_npts:
        peak1_range_end=timeline_npts-1
    peak1_range=(skip+bias_period_npts,peak1_range_end)


    # if we get this far, then we need a TOD to try to guess the modulation
    if TES is None or TES<1 or TES>self.NPIXELS:
        self.printmsg('determine_bias_modulation(): Invalid TES = %s' % TES,verbosity=1)
        return retval
    timeline = self.timeline(TES,timeline_index)
    if timeline is None:
        self.printmsg('determine_bias_modulation(): no Data!')
        return retval

    # try to find the peaks, otherwise return ipeak0=0, ipeak1=timeline_npts-1
    try:
        ipeak0=np.argmax(timeline[peak0_range[0]:peak0_range[1]])
        ipeak0+=peak0_range[0]
    except:
        ipeak0=0
    peak0=time_axis[ipeak0]

    try:
        ipeak1=np.argmax(timeline[peak1_range[0]:peak1_range[1]])
        ipeak1+=peak1_range[0]
    except:
        ipeak1=timeline_npts-1
    peak1=time_axis[ipeak1]
    self.bias_period = peak1-peak0

    retval['iperiod'] = self.bias_period
    retval['ipeak0'] = ipeak0
    retval['ipeak1'] = ipeak1
    retval['peak0'] = peak0
    retval['peak1'] = peak1
    for key in timeline_conversion_keys:
        self.timeline_conversion[key] = retval[key]
    return retval


def bias_phase(self):
    '''
    return the bias voltage phase when in Sine mode
    '''
    self.debugmsg('DEBUG: call to bias_phase() for ASIC %i' % self.asic)

    hktype = 'ASIC_SUMS'
    
    if hktype not in self.hk.keys():
        self.printmsg('No scientific housekeeping data!')
        return None

    sinekey = 'TES Sinus phase'
    if sinekey not in self.hk[hktype].keys():
        self.printmsg('No bias sine data!')
        return None

    # convert uint to +/- float, and normalize to amplitude +/- 1
    sineraw = self.hk[hktype][sinekey]
    if len(sineraw)==0:
        self.printmsg('bias sine data is empty!')
        return None
        
    if max(sineraw)==0: return None
    sinephase = np.array(sineraw,dtype=np.float64)
    idx_neg = np.where(sineraw > 32767)
    sinephase[idx_neg] -= 65536.0
    norm = max(abs(sinephase.max()),abs(sinephase.min()))
    sinephase = sinephase/norm

    # if we don't have the max/min bias voltage, then exit now
    if self.max_bias is None and self.min_bias is None:
        self.debugmsg('DEBUG: bias_phase() no min/max bias for ASIC %i' % self.asic)
        return sinephase
    

    # assign the vbias, Ites, Vtes, and Ptes for the timeline
    # For historical reasons, we prefix these with "timeline_"
    # so as not to confuse with vbias etc used in the I-V analysis
    # e.g. vbias for the I-V curve is a subset of the full timeline
    # The history is that the I-V stuff was done first
    amplitude = 0.5*(self.max_bias - self.min_bias)
    offset = self.min_bias + amplitude
    self.printmsg('DEBUG: bias_phase() : scaling vbias to max/min bias',verbosity=4)
    self.timeline_vbias = amplitude*sinephase + offset

    #2026-10-19 11:47:41 removing assigning physical units which is called only if required
    #2026-12-12 16:08:12 putting it back
    #2026-12-16 11:15:13 removed again
    #self.assign_physical_units()
    self.debugmsg('DEBUG: returning from call to bias_phase() for ASIC %i' % self.asic)
    
    return sinephase
