%% load all columns from the data %%
clear
clc
close all

data = readmatrix('Collagenase_Cyclic_2Hz.txt');

% set x to displacement and y to force
x = data(:,8);
y = data(:,4);

% decimate by 10
x = decimate(x,10);
y = decimate(y,10);

% plot the whole dataset
figure
plot(x,y)
xlabel('Displacement')
ylabel('Force')
title('Collagenase Cyclic Data')

% set start index by running length (x) then dividing by 2 to get the
% middle
startIdx = 2700;
cycles = 10;
ptsPerCycle = 50; %note 50 instead of 54 because of code from cycle_values

endIdx = startIdx + cycles*ptsPerCycle - 1;

% isolating 20 cycles
x20 = x(startIdx:endIdx);
y20 = y(startIdx:endIdx);

% plot the 20 isolated loops
figure
plot(x20,y20)

%% Record analysis parameters BEFORE shifting

actualStartIdx = startIdx;
actualEndIdx = endIdx;

xOffset = min(x20);
yOffset = min(y20);

actualCycles = cycles;
actualPtsPerCycle = ptsPerCycle;

% shift the cycles
x20 = x20 - min(x20);
y20 = y20 - min(y20);

% compute the boundary
k = boundary(x20,y20);

% plot the boundary
figure

plot(x20,y20,'k')

hold on

plot(x20(k),y20(k),'r','LineWidth',2)

% fill the area
fill(x20(k),y20(k), ...
    [0.8 0.8 1], ...
    'FaceAlpha',0.5)
% calculate the area
totalArea = polyarea(x20(k),y20(k));

% hysteresis per cycle
cycles = 10;
hysteresis = totalArea/cycles;
fprintf('Hysteresis = %.4f\n',hysteresis)

fprintf('\n===== ANALYSIS PARAMETERS =====\n')

fprintf('Start Index = %d\n', actualStartIdx);
fprintf('End Index = %d\n', actualEndIdx);

fprintf('Cycles = %d\n', actualCycles);
fprintf('Points Per Cycle = %d\n', actualPtsPerCycle);

fprintf('Displacement Offset = %.6f\n', xOffset);
fprintf('Force Offset = %.6f\n', yOffset);

fprintf('Total Area = %.6f\n', totalArea);
fprintf('Hysteresis = %.6f\n', hysteresis);

fprintf('===============================\n');