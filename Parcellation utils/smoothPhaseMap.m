function sPhaseMap = smoothPhaseMap(phaseMap,sigma)
sPhaseMap = atan2(imgaussfilt(sin(phaseMap),sigma),imgaussfilt(cos(phaseMap),sigma));