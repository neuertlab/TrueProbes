function Sx = maximalIntervalSets(An,Bn)
An = An(:);
Bn = Bn(:);
N = numel(An);
if N == 0
    Sx = {};
    return
elseif N == 1
    Sx = {1};
    return
end
lo = min(An,Bn);
hi = max(An,Bn);
%% --------------------------------------------------------
% Sort starts
% ---------------------------------------------------------
[startCoord,startOrder] = sort(lo);
[startPoints,~,startGroup] = unique(startCoord,'stable');
startsHere = accumarray(startGroup,startOrder,[],@(x){x});
%% --------------------------------------------------------
% Sort ends
% ---------------------------------------------------------
[endCoord,endOrder] = sort(hi);
%% --------------------------------------------------------
% Sweep
% ---------------------------------------------------------
active = false(N,1);
endPtr = 1;
maxPossibleSites = numel(startPoints);
Sx = cell(maxPossibleSites,1);
nSites = 0;
for k = 1:numel(startPoints)
    x = startPoints(k);
    % Remove intervals ending before this coordinate
    while endPtr <= N && endCoord(endPtr) < x
        active(endOrder(endPtr)) = false;
        endPtr = endPtr + 1;
    end
    % Add all events beginning here
    active(startsHere{k}) = true;
    % Last start coordinate always gives a maximal set
    if k == numel(startPoints)
        nSites = nSites + 1;
        Sx{nSites} = find(active).';
        continue
    end
    nextStart = startPoints(k+1);
    % -----------------------------------------------------
    % Determine whether something currently active
    % disappears before the next event enters.
    % -----------------------------------------------------
    if endPtr <= N && endCoord(endPtr) < nextStart
        nSites = nSites + 1;
        Sx{nSites} = find(active).';
    end
end
Sx = Sx(1:nSites);
end