%% x = decimated displacement data

% Detect valleys (cycle boundaries)
[~,locs] = findpeaks(-x,'MinPeakDistance',40);

% Points between consecutive valleys
cycleLengths = diff(locs);

% Estimated points per cycle
ptsPerCycle = round(median(cycleLengths));

fprintf('Points per cycle = %d\n',ptsPerCycle);

% Optional: inspect the detected valleys
figure
plot(x)
hold on
plot(locs,x(locs),'rv','MarkerFaceColor','r')
xlabel('Sample Number')
ylabel('Displacement')
title('Detected Cycle Boundaries')