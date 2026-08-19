% make interpolated licking rate from smoothFRfunction:
% using licking times vector
% using time base in seconds

function lick_density_interpolated = outputLickRate(lickTimesVector, timebase)

    % get convolved lick rate
    nRep = 1; % for whole trial 
    binsize = 0.1; % 100 ms bin 
    timeWin = [0 timebase(end)];
    smoothWin = 2;
    [smoothedLR,~] = smoothFR(lickTimesVector,nRep,binsize,timeWin,smoothWin);
    t = [timeWin(1):binsize:timeWin(2)]; t= t(1:end-1);
    % interpolate up to 2000 Hz sampling rate
    lick_density_interpolated = interp1(t,smoothedLR,timebase);

    % INTRODUCE OFFSET TO COMPENSATE FOR WINDOW?
    pad = zeros(200,1);
    lick_density_interpolated_shifted = [pad; lick_density_interpolated'];
    lick_density_interpolated_shifted = lick_density_interpolated_shifted(1:numel(lick_density_interpolated));
    lick_density_interpolated = lick_density_interpolated_shifted;

end
%%
function [smoothedFR,spikePSTH] = smoothFR(SpikeData,nRep,binsize,timeWin,smoothWin)
%Smooths binary data by convolving times with a gaussian filter
%
%Input:
    %SpikeData = matrix [time(relative to trial onset); trial #]
    %nRep = number of repeats in the stimulus
    %binsize = size of bin (in seconds) for histogram of spike data
    %timeWin = The time window (in seconds) of a single trial [start end]
    %smoothWin = Input for SmoothGaus function that gives the number of
    %            bins over which to smooth.
    
t = [timeWin(1):binsize:timeWin(2)];

f = histc(SpikeData, t)/(nRep*binsize); %dividing by nRep averages the number of spikes over the trials instead of just summing them and dividing by binsize makes it spikes per second instead of spikes per 5ms.

spikePSTH = f(1:end-1);

smoothedFR = SmoothGaus(spikePSTH, smoothWin);

end