function P = F_DiscretePoissonMultinomialMultiAny_V3(p, mode, base, opts)
% Poisson-Multinomial distribution via dynamic programming
% Supports log-space (L,S) with auto-switch from P-space.
%
% INPUT:
%   p    : (n x m x latent...) array of outcome probabilities
%   mode : 'P' (default) probability-space
%          'LS' log-space with support mask
%   base : 'e' (default) or numeric base for logs
%   opts : struct with optional fields:
%          .PrecisionCheckUpdate (default 0): if >0, enables extra checks
%
% OUTPUT:
%   P    : distribution over counts

if nargin < 4 || isempty(opts)
    opts.PrecisionCheckUpdate = 0;
end
if nargin < 3 || isempty(base)
    base = 'e';
end
if nargin < 2 || isempty(mode)
    mode = 'P';
end

numberOfDimensions = ndims(p);
latentDimensions = cell(1, numberOfDimensions-2);
[num_sites, num_outcomes, latentDimensions{:}] = size(p);
latentDims = [latentDimensions{:}];

% Collapse latent dims to check support
if numberOfDimensions > 2
    pmax = max(reshape(p,[num_sites,num_outcomes,numel(p)/(num_sites*num_outcomes)]),[],3);
else
    pmax = p;
end
K = sum(pmax > 0, 1); % max counts per outcome
sz = [K+1, latentDims];

% --- Initialization
if strcmp(mode,'P')
    P = ndSparse.build(sz, 0);
    % zero-count state (all outcomes at 0) => index 1 for each outcome dimension
    idx0 = num2cell(ones(1, num_outcomes));
    P(idx0{:}, :) = 1;
else
    % log-space
    L = ndSparse.build(sz, 0);
    S = ndSparse.build(sz, 0);
    idx0 = num2cell(ones(1, num_outcomes));
    L(idx0{:}, :) = 0;  % log(1)=0
    S(idx0{:}, :) = 1;  % true one
    mode = 'LS';
end

switchedToLS = false;
updateBaseNow = 0;

% --- Loop over trials
for i = 1:num_sites
    % Extract probabilities
    idxSite = [num2cell(i), repmat({':'},1,length(latentDims)+1)];
    pSite = reshape(p(idxSite{:}), [num_outcomes latentDims]);

    if strcmp(mode,'P') && ~switchedToLS
        % ----- Probability-space update -----
        [Pnew, switchNow] = updateTrialP(P, pSite);
        if switchNow
            % convert into (L,S) representation
            [L,S] = convertPtoLS(P, base);
            [L,S,updateBaseNow] = updateTrialLS(L,S,pSite,opts,base);
            mode = 'LS'; switchedToLS = true;
        else
            Z = rs_sum(Pnew, 1:length(K));
            Pnew = Pnew ./ Z;
            P = Pnew;
        end
    else
        % ----- Log-space update -----
        [L,S,updateBaseNow] = updateTrialLS(L,S,pSite,opts,base);
    end
    if updateBaseNow
        error('Numerical base update requested (not implemented).');
    end
end

% Back convert if log-space
if strcmp(mode,'LS')
    [L,S] = normalizeLS(L,S,K,base);
    P = backConvertLS(L,S,K,base);
end
end

function F = Fmask(L,S)
% Mask: true if not a true zero, false if (L==0 & S==0)
F = ~(L==0 & S==0);
end

function P = backConvertLS(L,S,outcomeDims,base)
% Convert (L,S) -> probability

isSparse = issparse(L) || isa(L,'ndSparse');

if isSparse
    if nargin < 4 || strcmp(base,'e') % natural log
        P = Fmask(L,S) .* spfun(@exp, L);
    else
        P = Fmask(L,S) .* spfun(@(x) base.^x, L);
    end
    % Preserve exact ones
    P((L==0).*(S==1)==1) = 1;
else
    mask = Fmask(L,S);
    if nargin < 4 || strcmp(base,'e')
        P = double(mask) .* exp(L);
    else
        P = double(mask) .* (base.^L);
    end
    % Preserve exact ones
    P((L==0) & (S==1)) = 1;
end

% Normalize across outcome dimensions
Z = rs_sum(P, 1:length(outcomeDims));
P = P ./ Z;
end

function [Lnew,Snew] = multiplyLS(Li,Si,Lj,Sj)
% Multiply two probabilities in log domain
Lnew = Fmask(Li,Si).*Fmask(Lj,Sj).*(Li+Lj);
Snew = (Si==1 & Sj==1); % only true 1*1 stays true 1
end

function [Lmerge,Smerge] = mergeLS(Lg,Sg,base)
% Merge by log-sum-exp, ignoring true zeros
if nargin < 3 || isempty(base)
    base = 'e';
end

if isempty(Lg)
    Lmerge = 0;
    Smerge = 0;
    return;
end

isSparse = issparse(Lg) || isa(Lg,'ndSparse');

if isSparse
    mask = Fmask(Lg,Sg);
    if ~nnz(mask)
        Lmerge = 0;
        Smerge = 0;
        return;
    end
    Lg = Lg(mask);
    Lmax = max(Lg(:));
    if strcmp(base,'e')
        contrib = spfun(@(x) exp(x - Lmax), Lg);
        sumContrib = sum(contrib(:));
        Lmerge = Lmax + spfun(@log, sumContrib);
    else
        contrib = spfun(@(x) base.^(x - Lmax), Lg);
        sumContrib = sum(contrib(:));
        Lmerge = Lmax + spfun(@log, sumContrib) / log(base);
    end
    Smerge = (Lmerge==0);
else
    mask = Fmask(Lg,Sg);
    if ~any(mask(:))
        Lmerge = 0;
        Smerge = 0;
        return;
    end
    Lvalid = Lg(mask);
    Lmax = max(Lvalid);
    if strcmp(base,'e')
        contrib = sum(exp(Lvalid - Lmax));
        Lmerge = Lmax + log(contrib);
    else
        contrib = sum(base.^(Lvalid - Lmax));
        Lmerge = Lmax + log(contrib)/log(base);
    end
    Smerge = (Lmerge==0);
end
end

function [S,D] = rs_sum(S,D)
% Recursive sum across dimensions in D
if ~isempty(D)
    S = sum(S, D(1));
    D(1) = [];
    [S,D] = rs_sum(S,D);
end
end

function [S,D] = rs_max(S,D)
% Recursive max across dimensions in D
if ~isempty(D)
    S = max(S,[],D(1));
    D(1) = [];
    [S,D] = rs_max(S,D);
end
end

function [Lnorm,Snorm] = normalizeLS(L,S,outcomeDims,base)
% Normalize in log-space across outcome dimensions
if nargin < 4
    base = 'e';
end

NumberOfLatentDims = ndims(L) - length(outcomeDims);

F = Fmask(L,S);
Lind = num2cell(L, 1:length(outcomeDims));
Find = num2cell(F, 1:length(outcomeDims));

% Compute log-sum-exp per latent slice using full arrays to avoid ndSparse recursion
[Zind,~] = cellfun(@(x,y) Lmerge_Func(full(x),logical(full(y)),base), Lind, Find, 'Un', 0);

% Assemble Z as ndSparse aligned with L/S
Zind = cellfun(@full,Zind,'Un',0);
Zist = squeeze(Zind);
Zflat = [Zist{:}];

Zcoord = cell(1,NumberOfLatentDims);
[Zcoord{:}] = ind2sub(size(Zist), 1:numel(Zist));
Zcoord = cellfun(@transpose, Zcoord, 'Un', 0);
Zcoord_table = [Zcoord{:}];

Znorm = ndSparse.build([ones(numel(Zist),length(outcomeDims)) Zcoord_table], Zflat, [size(Zind)]);

Lnorm = L - repmat(Znorm, size(L)-size(Lind)+1).*F;
Snorm = S;
end

function [Lmerged_G,Smerged_G] = Lmerge_Func(Lg,mask,base)
% Group-wise log-sum-exp (numeric inputs only)
if ~any(mask(:))
    Lmerged_G = 0;
    Smerged_G = 0;
    return;
end
Lgm = Lg(mask);
Lmax = max(Lgm);
if strcmp(base,'e')
    Lmerged_G = Lmax + log(sum(exp(Lgm - Lmax)));
else
    Lmerged_G = Lmax + log(sum(base.^(Lgm - Lmax))) / log(base);
end
Smerged_G = (Lmerged_G == 0);
end

function [L,S] = convertPtoLS(P,base)
% Convert probability distribution into (L,S)
if nargin < 2
    base = 'e';
end
isSparse = issparse(P) || isa(P,'ndSparse');

S = ndSparse.build(size(P), 0);

if isSparse
    if strcmp(base,'e')
        L = spfun(@log, P);
    else
        L = spfun(@log, P)/log(base);
    end
    maskOnes = (P==1);
    L(maskOnes) = 0;
    S(maskOnes) = 1;
else
    if strcmp(base,'e')
        L = log(P);
    else
        L = log(P)/log(base);
    end
    maskOnes = (P==1);
    L(maskOnes) = 0;
    S(maskOnes) = 1;
end
end

function [Pnew, switchNow] = updateTrialP(P,pSite)
% Update in probability-space, check for underflow
switchNow = false;
num_outcomes = size(pSite,1);
latentDims = size(pSite);
latentDims = latentDims(2:end);
sz = size(P);
Pnew = ndSparse.build(sz,0);

% --- Compute "none" probability ---
piNone = ndSparse(1 - sum(pSite,1)); % [latentDims...]

% --- Active states in current P ---
subsCell = cell(1, ndims(P));
linear_indx = find(P);
if isempty(linear_indx)
    linear_indx = sub2ind(sz, ones(1, num_outcomes+numel(latentDims)));
end
[subsCell{:}] = ind2sub(size(P), linear_indx);

counts = cell2mat(subsCell(:,1:num_outcomes)) - 1;
current_Probabilities = P(linear_indx);
current_Probabilities = current_Probabilities(:);

probsNo_BindingEvents = reshape(piNone,[],1);
if ~isempty(latentDims)
    latentIdx = cell2mat(subsCell(:,num_outcomes+1:end));
    latentSubs = num2cell(latentIdx,1);
    linLatent = sub2ind(latentDims,latentSubs{:});
    probsNo_BindingEvents_Latent = probsNo_BindingEvents(linLatent);
else
    latentIdx = zeros(numel(linear_indx),0);
    latentSubs = {};
    probsNo_BindingEvents_Latent = probsNo_BindingEvents;
end

wNone = current_Probabilities .* probsNo_BindingEvents_Latent;

% Underflow detection (numeric only)
if any((current_Probabilities>0) & (probsNo_BindingEvents_Latent>0) & (wNone==0))
    switchNow = true; return;
end

argsNone = [num2cell(counts + 1,1), latentSubs];
linIdxNone = sub2ind(sz, argsNone{:});
tmpNone = accumarray(linIdxNone, full(wNone), [prod(sz),1]);
Pnew = Pnew + ndSparse(reshape(tmpNone, sz));

for j = 1:num_outcomes
    mask = counts(:,j) < sz(j)-1;
    if ~any(mask), continue; end

    countsInc = counts(mask,:);
    countsInc(:,j) = countsInc(:,j) + 1;
    valuesToIncrement_Probabilities = current_Probabilities(mask);

    idxOutcome = [num2cell(j), repmat({':'},1,length(latentDims))];
    probs_BindingEvent_J = reshape(pSite(idxOutcome{:}), [], 1);

    if ~isempty(latentDims)
        latentIdxInc = latentIdx(mask,:);
        latentSubsInc = num2cell(latentIdxInc,1);
        latentLinInc = sub2ind(latentDims,latentSubsInc{:});
        probs_BindingEvent_J_Latent = probs_BindingEvent_J(latentLinInc);
    else
        latentSubsInc = {};
        probs_BindingEvent_J_Latent = probs_BindingEvent_J;
    end

    wJ = valuesToIncrement_Probabilities .* probs_BindingEvent_J_Latent;

    if any((valuesToIncrement_Probabilities>0) & (probs_BindingEvent_J_Latent>0) & (wJ==0))
        switchNow = true; return;
    end

    countsIncPlus = countsInc + 1;
    subsColsInc = num2cell(countsIncPlus,1);
    argsInc = [subsColsInc, latentSubsInc];
    linIdxInc = sub2ind(sz, argsInc{:});

    tmpJ = accumarray(linIdxInc, full(wJ), [prod(sz),1]);
    Pnew = Pnew + ndSparse(reshape(tmpJ, sz));
end
end

function [Lnew, Snew, updateBaseNow] = updateTrialLS(L, S, pSite, opts, base)
% Update a single trial in log-space using L & S ndSparse arrays
if nargin < 5, base = 'e'; end
if nargin < 4 || isempty(opts), opts.PrecisionCheckUpdate = 0; end

updateBaseNow = false;

num_outcomes = size(pSite,1);
latentDims = size(pSite); latentDims = latentDims(2:end);

sz = size(L);
Lnew = ndSparse.build(sz, 0);
Snew = ndSparse.build(sz, 0);

% "none" probability
piNone = ndSparse(1 - sum(pSite,1)); % [latentDims...]

% Active indices
linear_idx = find(Fmask(L,S));
if isempty(linear_idx)
    linear_idx = sub2ind(sz, ones(1, num_outcomes+numel(latentDims)));
end
subsCell = cell(1, ndims(L));
[subsCell{:}] = ind2sub(sz, linear_idx);

counts = cell2mat(subsCell(:,1:num_outcomes)) - 1;
current_L = L(linear_idx);
current_S = S(linear_idx);
current_L = current_L(:);
current_S = current_S(:);

probsNo = reshape(piNone, [], 1);
if ~isempty(latentDims)
    latentIdx = cell2mat(subsCell(:,num_outcomes+1:end));
    latentSubs = num2cell(latentIdx,1);
    linLatent = sub2ind(latentDims, latentSubs{:});
    [L_No, S_No] = convertPtoLS(probsNo(linLatent), base);
else
    latentIdx = zeros(numel(linear_idx),0);
    latentSubs = {};
    [L_No, S_No] = convertPtoLS(probsNo, base);
end

% --- Update "none" outcome ---
[Lnone, Snone] = multiplyLS(current_L, current_S, L_No, S_No);

argsNone = [num2cell(counts + 1,1), latentSubs];
linIdxNone = sub2ind(sz, argsNone{:});
uIdxNone = unique(linIdxNone);

% Convert to full before concatenation and splitapply
Lnone_All = [full(Lnew(uIdxNone)); full(Lnone)];
Snone_All = [full(Snew(uIdxNone)); full(Snone)];
linIdxNone_All = [uIdxNone; linIdxNone];

[None_Groups, None_Group_ID] = findgroups(linIdxNone_All);
mask_None_All = Fmask(Lnone_All, Snone_All);

[Lmerged_G, Smerged_G] = splitapply(@(Lg,Mask) Lmerge_Func(Lg,Mask,base), Lnone_All, mask_None_All, None_Groups);

% map back only to positions that had at least one valid contributor
num_in_mask = splitapply(@sum, double(mask_None_All), None_Groups);
valid = (num_in_mask > 0);
idx_map = None_Group_ID(valid);
Lnew(idx_map) = Lmerged_G(valid);
Snew(idx_map) = Smerged_G(valid);

% --- Update each outcome j ---
for j = 1:num_outcomes
    mask = counts(:,j) < sz(j)-1;
    if ~any(mask), continue; end

    countsInc = counts(mask,:);
    countsInc(:,j) = countsInc(:,j)+1;
    values_L = current_L(mask);
    values_S = current_S(mask);

    idxOutcome = [num2cell(j), repmat({':'},1,length(latentDims))];
    probsJ = reshape(pSite(idxOutcome{:}), [], 1);

    if ~isempty(latentDims)
        latentIdxInc = latentIdx(mask,:);
        latentSubsInc = num2cell(latentIdxInc,1);
        latentLinInc = sub2ind(latentDims, latentSubsInc{:});
        [L_J, S_J] = convertPtoLS(probsJ(latentLinInc), base);
    else
        latentSubsInc = {};
        [L_J, S_J] = convertPtoLS(probsJ, base);
    end

    [Lprod, Sprod] = multiplyLS(values_L, values_S, L_J, S_J);

    countsIncPlus = countsInc + 1;
    subsColsInc = num2cell(countsIncPlus,1);
    argsInc = [subsColsInc, latentSubsInc];
    linIdxInc = sub2ind(sz, argsInc{:});
    uIdxInc = unique(linIdxInc);

    % Convert to full before concatenation and splitapply
    Lprod_All = [full(Lnew(uIdxInc)); full(Lprod)];
    Sprod_All = [full(Snew(uIdxInc)); full(Sprod)];
    linIdxInc_All = [uIdxInc; linIdxInc];

    [IncJ_Groups, IncJ_Group_ID] = findgroups(linIdxInc_All);
    mask_Prod_All = Fmask(Lprod_All, Sprod_All);

    [Lmerged_G, Smerged_G] = splitapply(@(Lg,Mask) Lmerge_Func(Lg,Mask,base), Lprod_All, mask_Prod_All, IncJ_Groups);

    num_in_mask = splitapply(@sum, double(mask_Prod_All), IncJ_Groups);
    valid = (num_in_mask > 0);
    idx_map = IncJ_Group_ID(valid);
    Lnew(idx_map) = Lmerged_G(valid);
    Snew(idx_map) = Smerged_G(valid);
end
end