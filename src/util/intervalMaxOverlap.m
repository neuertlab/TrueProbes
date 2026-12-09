function maxOverlap = intervalMaxOverlap(An,Bn)
An = An(:);
Bn = Bn(:);
N = numel(An);
if N == 0
    maxOverlap = uint32(0);
    return
elseif N == 1
    maxOverlap = uint32(1);
    return
end
lo = sort(min(An,Bn));
hi = sort(max(An,Bn));
iStart = 1;
iEnd = 1;
active = uint32(0);
maxOverlap = uint32(0);
while iStart <= N
    % Closed intervals:
    % a start at the same coordinate as an end overlaps it.
    if iEnd > N || lo(iStart) <= hi(iEnd)
        active = active + 1;
        if active > maxOverlap
            maxOverlap = active;
        end
        iStart = iStart + 1;
    else
        active = active - 1;
        iEnd = iEnd + 1;
    end
end
end

