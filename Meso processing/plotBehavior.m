function[ab]= plotBehavior(Behavior_animals,tstamps,h,ax,color)
if nargin==5, c=color; else, c = 'k'; end
meanPop_Behavior_animals=nanmean(Behavior_animals,2);
numAnimals=size(Behavior_animals,2);
stdPop_Behavior_animals=nanstd(Behavior_animals,0,2);
semPop_Behavior_animals=stdPop_Behavior_animals./sqrt(numAnimals);
upperSEM=meanPop_Behavior_animals+semPop_Behavior_animals;
lowerSEM=meanPop_Behavior_animals-semPop_Behavior_animals;
set(0, 'CurrentFigure', h);
set(gcf,'CurrentAxes',ax)
plot(tstamps,meanPop_Behavior_animals,'k');box off;hold on;
xfill=[tstamps; flipud(tstamps)];
yfill=[lowerSEM;flipud(upperSEM)];
ab=fill(xfill,yfill,c,'EdgeColor','None','facealpha',.5) ;
end 