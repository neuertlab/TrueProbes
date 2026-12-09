function melting_temp = BioSeqUtil_MeltingTemp(seq,method,parameters)
if (nargin<3)
	parameters = struct();
end
if ~isfield(parameters,'correction_method')
	parameters.correction_method = 'fmd';
end
    %(seq, doCheck, strict, valueset, userset, Na, K, Tris, Mg, dNTPs, saltcorr, mismatch)
    switch method 
        case 'PAN'
			if ~isfield(parameters,'Na')
				parameters.Na = 390;
			end
			if ~isfield(parameters,'fmd')
				parameters.fmd = 30;
			end
			if ~isfield(parameters,'dnac1')
				parameters.dnac1 = 5;
			end
			if ~isfield(parameters,'dnac2')
				parameters.dnac2 = 0;
			end
			melting_temp = Tm_NN(seq,'nn_table',DNA_NN4(),'Na',parameters.Na,'dnac1',parameters.dnac1,'dnac2',parameters.dnac2);
        case 'PS'
			if ~isfield(parameters,'Na')
				parameters.Na = 390;
			end
			if ~isfield(parameters,'fmd')
				parameters.fmd = 50;
			end
			if ~isfield(parameters,'dnac1')
				parameters.dnac1 = 25;
			end
			if ~isfield(parameters,'dnac2')
				parameters.dnac2 = 25;
			end
			if ~isfield(parameters,'saltcorr')
				parameters.saltcorr = 5;
			end
			if ~isfield(parameters,'correction_method')
				parameters.correction_method = 5;
			end
        	melting_temp = Tm_NN(seq,'nn_table',DNA_NN3(),'Na',parameters.Na,'dnac1',parameters.dnac1,'dnac2',parameters.dnac2,'saltcorr',parameters.saltcorr);
    end
	melting_temp = chem_correction(melting_temp,parameters.correction_method,parameters.(parameters.correction_method));
end

function melting_temp = Tm_NN(seq, varargin)
%TM_NN Return the Tm using nearest-neighbor thermodynamics.
% MATLAB port of the provided Python/Biopython implementation.
%
% Requires:
%   - salt_correction(Na,K,Tris,Mg,dNTPs,method,seq)  (your earlier MATLAB port)
%   - default tables as containers.Map: DNA_NN3(), DNA_TMM1(), DNA_IMM1(), DNA_DE1()
%
% Name/value parameters (defaults match the Python function):
%   'check'    true
%   'strict'   true
%   'c_seq'    []      (if empty: perfect complement of seq)
%   'shift'    0
%   'nn_table' []      (if empty: DNA_NN3())
%   'tmm_table'[]      (if empty: DNA_TMM1())
%   'imm_table'[]      (if empty: DNA_IMM1())
%   'de_table' []      (if empty: DNA_DE1())
%   'dnac1'    25      nM
%   'dnac2'    25      nM
%   'selfcomp' false
%   'Na'       50      mM
%   'K'        0       mM
%   'Tris'     0       mM
%   'Mg'       0       mM
%   'dNTPs'    0       mM
%   'saltcorr' 5       (0 means none)

% -------------------- parse inputs --------------------
p = inputParser;
p.addRequired('seq', @(x)ischar(x) || isstring(x));

p.addParameter('check', true,  @(x)islogical(x) || isnumeric(x));
p.addParameter('strict', true, @(x)islogical(x) || isnumeric(x));
p.addParameter('c_seq', [],    @(x)ischar(x) || isstring(x) || isempty(x));
p.addParameter('shift', 0,     @(x)isnumeric(x) && isscalar(x));

p.addParameter('nn_table', [],  @(x)isempty(x) || isa(x,'containers.Map'));
p.addParameter('tmm_table', [], @(x)isempty(x) || isa(x,'containers.Map'));
p.addParameter('imm_table', [], @(x)isempty(x) || isa(x,'containers.Map'));
p.addParameter('de_table', [],  @(x)isempty(x) || isa(x,'containers.Map'));

p.addParameter('dnac1', 25,    @(x)isnumeric(x) && isscalar(x));
p.addParameter('dnac2', 25,    @(x)isnumeric(x) && isscalar(x));
p.addParameter('selfcomp', false, @(x)islogical(x) || isnumeric(x));

p.addParameter('Na', 50,       @(x)isnumeric(x) && isscalar(x));
p.addParameter('K', 0,         @(x)isnumeric(x) && isscalar(x));
p.addParameter('Tris', 0,      @(x)isnumeric(x) && isscalar(x));
p.addParameter('Mg', 0,        @(x)isnumeric(x) && isscalar(x));
p.addParameter('dNTPs', 0,     @(x)isnumeric(x) && isscalar(x));
p.addParameter('saltcorr', 5,  @(x)isnumeric(x) && isscalar(x));

p.parse(seq, varargin{:});
S = p.Results;

% defaults for tables
if isempty(S.nn_table),  S.nn_table  = DNA_NN3();  end
if isempty(S.tmm_table), S.tmm_table = DNA_TMM1(); end
if isempty(S.imm_table), S.imm_table = DNA_IMM1(); end
if isempty(S.de_table),  S.de_table  = DNA_DE1();  end

% strings
seq = upper(char(string(S.seq)));

if isempty(S.c_seq)
    c_seq = seqcomplement(seq);
else
    c_seq = upper(char(string(S.c_seq)));
end

if S.check
    seq   = check(seq,  'Tm_NN');
    c_seq = check(c_seq,'Tm_NN');
end

tmp_seq  = seq;
tmp_cseq = c_seq;

delta_h = 0;
delta_s = 0;
d_h = 1; % MATLAB index (Python 0)
d_s = 2;

% --- Dangling ends? (MATLAB translation of the provided Python block) ---

if (S.shift ~= 0) || (length(seq) ~= length(c_seq))
    % Align both sequences using the shift parameter
    if S.shift > 0
        tmp_seq = [repmat('.', 1, S.shift) seq];
    elseif S.shift < 0
        tmp_cseq = [repmat('.', 1, abs(S.shift)) c_seq];
    end

    % Pad the shorter one with '.' so lengths match
    if length(tmp_cseq) > length(tmp_seq)
        tmp_seq = [tmp_seq repmat('.', 1, length(tmp_cseq) - length(tmp_seq))];
    elseif length(tmp_cseq) < length(tmp_seq)
        tmp_cseq = [tmp_cseq repmat('.', 1, length(tmp_seq) - length(tmp_cseq))];
    end

    % Remove "over-dangling" ends: while either starts with ".."
    while startsWith(tmp_seq, "..") || startsWith(tmp_cseq, "..")
        tmp_seq  = tmp_seq(2:end);
        tmp_cseq = tmp_cseq(2:end);
    end
    % Remove "over-dangling" ends: while either ends with ".."
    while endsWith(tmp_seq, "..") || endsWith(tmp_cseq, "..")
        tmp_seq  = tmp_seq(1:end-1);
        tmp_cseq = tmp_cseq(1:end-1);
    end

    % Now for the dangling ends
    if startsWith(tmp_seq, ".") || startsWith(tmp_cseq, ".")
        left_de = [tmp_seq(1:2) '/' tmp_cseq(1:2)];
        try
            v = S.de_table(left_de); % v = [dH dS]
            delta_h = delta_h + v(d_h);
            delta_s = delta_s + v(d_s);
        catch

        end
        tmp_seq  = tmp_seq(2:end);
        tmp_cseq = tmp_cseq(2:end);
    end

    if endsWith(tmp_seq, ".") || endsWith(tmp_cseq, ".")
        % right_de = reverse(last2(tmp_cseq)) + "/" + reverse(last2(tmp_seq))
        right_de = [reverse(tmp_cseq(end-1:end)) '/' reverse(tmp_seq(end-1:end))];
        try
            v = S.de_table(right_de);
            delta_h = delta_h + v(d_h);
            delta_s = delta_s + v(d_s);
        catch
         
        end
        tmp_seq  = tmp_seq(1:end-1);
        tmp_cseq = tmp_cseq(1:end-1);
    end
end

% --- Now for terminal mismatches ---

left_tmm = [reverse(tmp_cseq(1:2)) '/' reverse(tmp_seq(1:2))];
if isKey(S.tmm_table, left_tmm)
    v = S.tmm_table(left_tmm);
    delta_h = delta_h + v(d_h);
    delta_s = delta_s + v(d_s);
    tmp_seq  = tmp_seq(2:end);
    tmp_cseq = tmp_cseq(2:end);
end

right_tmm = [tmp_seq(end-1:end) '/' tmp_cseq(end-1:end)];
if isKey(S.tmm_table, right_tmm)
    v = S.tmm_table(right_tmm);
    delta_h = delta_h + v(d_h);
    delta_s = delta_s + v(d_s);
    tmp_seq  = tmp_seq(1:end-1);
    tmp_cseq = tmp_cseq(1:end-1);
end

% --- Initiation terms ---

v = S.nn_table('init');  
delta_h = delta_h + v(d_h);  
delta_s = delta_s + v(d_s);

if gc_fraction(seq,"ignore") == 0
    v = S.nn_table('init_allA/T'); 
    delta_h = delta_h + v(d_h); 
    delta_s = delta_s + v(d_s);
else
    v = S.nn_table('init_oneG/C'); 
    delta_h = delta_h + v(d_h); 
    delta_s = delta_s + v(d_s);
end

% --- Type: Penalty if 5' end is T (and if 3' end is A, per original code) ---
if startsWith(seq, "T")
    v = S.nn_table('init_5T/A');
    delta_h = delta_h + v(d_h);
    delta_s = delta_s + v(d_s);
end
if endsWith(seq, "A")
    v = S.nn_table('init_5T/A');
    delta_h = delta_h + v(d_h);
    delta_s = delta_s + v(d_s);
end

% --- Type: Different values for G/C or A/T terminal basepairs ---
ends2 = [seq(1) seq(end)];
AT = sum(ends2 == 'A') + sum(ends2 == 'T');
GC = sum(ends2 == 'G') + sum(ends2 == 'C');

v = S.nn_table('init_A/T');
delta_h = delta_h + v(d_h) * AT;
delta_s = delta_s + v(d_s) * AT;

v = S.nn_table('init_G/C');
delta_h = delta_h + v(d_h) * GC;
delta_s = delta_s + v(d_s) * GC;

% --- Finally, the "zipping" ---
for basenumber = 1:(length(tmp_seq) - 1)
    neighbors = [tmp_seq(basenumber:basenumber+1) '/' tmp_cseq(basenumber:basenumber+1)];
    neighbors_rev = reverse(neighbors);

    if isKey(S.imm_table, neighbors)
        v = S.imm_table(neighbors);
        delta_h = delta_h + v(d_h);
        delta_s = delta_s + v(d_s);
    elseif isKey(S.imm_table, neighbors_rev)
        v = S.imm_table(neighbors_rev);
        delta_h = delta_h + v(d_h);
        delta_s = delta_s + v(d_s);
    elseif isKey(S.nn_table, neighbors)
        v = S.nn_table(neighbors);
        delta_h = delta_h + v(d_h);
        delta_s = delta_s + v(d_s);
    elseif isKey(S.nn_table, neighbors_rev)
        v = S.nn_table(neighbors_rev);
        delta_h = delta_h + v(d_h);
        delta_s = delta_s + v(d_s);
    else
        key_error(neighbors, logical(S.strict));
    end
end

% --- Concentration term ---
k = (S.dnac1 - (S.dnac2 / 2.0)) * 1e-9; % M
if logical(S.selfcomp)
    k = S.dnac1 * 1e-9;
    v = S.nn_table('sym');
    delta_h = delta_h + v(d_h);
    delta_s = delta_s + v(d_s);
end

R = 1.987; % cal/(mol*K)

% --- Salt correction ---
corr = 0;
if ~isempty(S.saltcorr) && S.saltcorr ~= 0
    corr = salt_correction(S.Na, S.K, S.Tris, S.Mg, S.dNTPs, S.saltcorr, seq);
end
if S.saltcorr == 5
    delta_s = delta_s + corr;
end

% --- Compute melting temperature ---
melting_temp = (1000 * delta_h) / (delta_s + (R * log(k))) - 273.15;

if ismember(S.saltcorr, [1 2 3 4])
    melting_temp = melting_temp + corr;
elseif ismember(S.saltcorr, [6 7])
    % Tm = 1/(1/Tm + corr)
    melting_temp = 1 / (1 / (melting_temp + 273.15) + corr) - 273.15;
end

% (end of function: return melting_temp)


end
function seq = check(seq, method)
%CHECK_SEQ Sanitize sequence for the chosen method (similar to Biopython _check).
% - Removes whitespace
% - Uppercases
% - RNA back-transcribe (U -> T)
% - Filters to allowed alphabet depending on method

if isstring(seq) || ischar(seq)
    seq = char(seq);
else
    error('seq must be char or string');
end

seq = upper(regexprep(seq, '\s+', ''));  % remove whitespace
seq = strrep(seq, 'U', 'T');             % RNA -> DNA

switch method
    case 'Tm_Wallace'
        % Wallace ignores non-DNA chars; keep as-is (post cleanup)
        return;
    case 'Tm_GC'
        baseset = 'ABCDGHIKMNRS TVWXY'; %#ok<NASGU>
        allowed = ['A','B','C','D','G','H','I','K','M','N','R','S','T','V','W','X','Y'];
    case 'Tm_NN'
        allowed = ['A','C','G','T','I'];
    otherwise
        error('Unknown method: %s', method);
end

mask = ismember(seq, allowed);
seq  = seq(mask);
end
function table = make_table(oldtable, values)
%MAKE_TABLE Return a thermodynamic parameter table (similar to Python dict).
%
% table = make_table()
% table = make_table(oldtable)
% table = make_table(oldtable, values)
%
% Inputs
%   oldtable : containers.Map (existing table). If empty/missing, a default
%              table with the standard keys is created, all values [0 0].
%   values   : containers.Map or struct with fields matching keys to update.
%              Each value should be a 1x2 numeric vector [dH dS].
%
% Output
%   table    : containers.Map with char keys and 1x2 double values.

if nargin < 1 || isempty(oldtable)
    % Default table (all zeros)
    keys = { ...
        'init','init_A/T','init_G/C','init_oneG/C','init_allA/T','init_5T/A','sym', ...
        'AA/TT','AT/TA','TA/AT','CA/GT','GT/CA','CT/GA','GA/CT','CG/GC','GC/CG','GG/CC' ...
        };
    zeroVals = repmat({[0 0]}, size(keys));
    table = containers.Map(keys, zeroVals);
else
    % Copy old table
    if ~isa(oldtable, 'containers.Map')
        error('oldtable must be a containers.Map');
    end
    table = containers.Map(oldtable.keys, oldtable.values);
end

if nargin < 2 || isempty(values)
    return;
end

% Update table with new/overridden values
if isa(values, 'containers.Map')
    vkeys = values.keys;
    for i = 1:numel(vkeys)
        k = vkeys{i};
        table(k) = values(k);
    end
elseif isstruct(values)
    f = fieldnames(values);
    for i = 1:numel(f)
        k = f{i};
        table(k) = values.(k);
    end
else
    error('values must be a containers.Map or a struct');
end
end

function corr = salt_correction(Na, K, Tris, Mg, dNTPs, method, seq)
%SALT_CORRECTION Calculate a term to correct Tm for salt ions.
%
% Depending on the Tm calculation, the term will correct Tm or entropy:
%  - methods 1-4: Tm(new) = Tm(old) + corr
%  - method 5:   deltaS(new) = deltaS(old) + corr
%  - methods 6-7: Tm(new) = 1/(1/Tm(old) + corr)
%
% Inputs (all concentrations in mM):
%   Na, K, Tris, Mg, dNTPs : ion concentrations (mM)
%   method                : 1..7
%   seq                   : nucleotide sequence (char/string), required for 5-7
%
% Notes:
%   [Na_eq] = [Na+] + [K+] + [Tris]/2 + 120*sqrt([Mg2+] - [dNTPs])
%   if [dNTPs] >= [Mg2+], then [Na_eq] = [Na+] + [K+] + [Tris]/2
%
% Example:
%   corr = salt_correction(50,0,0,0,0,1,"");

if nargin < 7, seq = ""; end
if nargin < 6 || isempty(method), method = 1; end
if nargin < 5 || isempty(dNTPs), dNTPs = 0; end
if nargin < 4 || isempty(Mg), Mg = 0; end
if nargin < 3 || isempty(Tris), Tris = 0; end
if nargin < 2 || isempty(K), K = 0; end
if nargin < 1 || isempty(Na), Na = 0; end

if isstring(seq), seq = char(seq); end

if ismember(method, [5 6 7]) && (isempty(seq) || all(isspace(seq)))
    error("sequence is missing (is needed to calculate GC content or sequence length).");
end

corr = 0;
if isempty(method) || method == 0
    return;
end

Mon = Na + K + Tris/2.0;   % mM
mg  = Mg * 1e-3;           % M (lowercase = molar)

% Na equivalent according to von Ahsen et al. (2001), except for method 7:
if (K + Mg + Tris + dNTPs) > 0 && method ~= 7 && dNTPs < Mg
    Mon = Mon + 120 * sqrt(Mg - dNTPs); % still in mM inside sqrt (as in original)
end
mon = Mon * 1e-3;          % M

% ln = log, log10 = log10 in MATLAB
if ismember(method, 1:6) && mon == 0
    error("Total ion concentration of zero is not allowed in this method.");
end

switch method
    case 1
        corr = 16.6 * log10(mon);

    case 2
        corr = 16.6 * log10(mon / (1.0 + 0.7 * mon));

    case 3
        corr = 12.5 * log10(mon);

    case 4
        corr = 11.7 * log10(mon);

    case 5
        corr = 0.368 * (length(seq) - 1) * log(mon);

    case 6
        gc = gc_fraction(seq,"ignore");
        corr = ((4.29 * gc - 3.95) * 1e-5 * log(mon)) + 9.40e-6 * (log(mon)^2);

    case 7
        % Owczarzy et al. (2008)
        a = 3.92; b = -0.911; c = 6.26; d = 1.42;
        e = -48.2; f = 52.5;  g = 8.31;

        if dNTPs > 0
            dntps = dNTPs * 1e-3;  % M
            ka = 3e4;              % dissociation constant for Mg:dNTP

            % Free Mg2+ calculation:
            mg = (-(ka*dntps - ka*mg + 1.0) + sqrt((ka * dntps - ka * mg + 1.0)^2 + 4.0 * ka * mg)) / (2.0 * ka);
        end

        if Mon > 0
            R = sqrt(mg) / mon;
            if R < 0.22
                corr = (4.29*gc_fraction(seq, "ignore") - 3.95)* ...
                    1e-5*log(mon) + 9.40e-6 * log(mon)^2;
            elseif (R < 6.0)
                a = 3.92*(0.843 - 0.352*sqrt(mon) * log(mon));
                d = 1.42*(1.279 - 4.03e-3*log(mon) - 8.03e-3*log(mon)^2);
                g = 8.31 * (0.486 - 0.258*log(mon)+5.25e-3*log(mon)^3);
                corr = (a + b * math.log(mg) + (gc_fraction(seq, "ignore"))*(c + d*log(mg)) + (1 / (2.0*(length(seq) - 1)))* (e + f*log(mg) + g *log(mg)^2)) * 1e-5;
            end
        else
            corr = (a + b * math.log(mg) + (gc_fraction(seq, "ignore"))*(c + d*log(mg)) + (1 / (2.0*(length(seq) - 1)))* (e + f*log(mg) + g *log(mg)^2)) * 1e-5;
        end
end
% Turn black code style on
%fmt: on
if method > 7
    error("Allowed values for parameter 'method' are 1-7.")
end
end


function melting_temp = chem_correction(melting_temp,varargin)

%CHEM_CORRECTION Correct a given Tm for DMSO and formamide.
%
% Inputs:
%   melting_temp : melting temperature
%   DMSO         : percent DMSO
%   fmd          : formamide concentration (percent if fmdmethod=1, molar if fmdmethod=2)
%   DMSOfactor   : decrease in Tm per percent DMSO (default 0.75)
%   fmdfactor    : decrease in Tm per percent formamide (default 0.65)
%   fmdmethod    : 1 or 2 (default 1)
%   GC           : GC content in percent (required for fmdmethod=2)
%
% Notes:
%   - fmdmethod=1: Tm = Tm - fmdfactor * (%formamide)
%   - fmdmethod=2: Tm = Tm + (0.453*(GC/100) - 2.88) * [formamide in molar]
p = inputParser;
p.addRequired('melting_temp',  @(x)isnumeric(x) && isscalar(x));
p.addParameter('DMSO', false,    @(x)isnumeric(x) && isscalar(x));
p.addParameter('DMSOfactor', 0.75,    @(x)isnumeric(x) && isscalar(x));
p.addParameter('fmd', false, @(x)islogical(x) || isnumeric(x));
p.addParameter('fmdmethod', 1,       @(x)isnumeric(x) && isscalar(x));
p.addParameter('fmdfactor', 0.65,         @(x)isnumeric(x) && isscalar(x));
p.addParameter('urea', false, @(x)islogical(x) || isnumeric(x));
p.addParameter('UreaFactor', 2.25,         @(x)isnumeric(x) && isscalar(x));

p.addParameter('GC', [],         @(x)isnumeric(x) && isscalar(x));
p.parse(melting_temp, varargin{:});
S = p.Results;
melting_temp = S.melting_temp;

if S.DMSO ~= 0
    melting_temp = melting_temp - S.DMSOfactor * S.DMSO;
end

if S.urea ~= 0
    melting_temp = melting_temp - S.UreaFactor * S.urea;
end

if S.fmd ~= 0
    if S.fmdmethod == 1
        % fmd given in percent
        melting_temp = melting_temp - S.fmdfactor * S.fmd;
    elseif fmdmethod == 2
        if isempty(GC) || GC < 0
            error("'GC' is missing or negative");
        end
        % fmd given in molar
        melting_temp = melting_temp + (0.453 * (GC / 100.0) - 2.88) * S.fmd;
    else
        error("'fmdmethod' must be 1 or 2");
    end
end
end

function melting_temp = Tm_Wallace(seq, doCheck, strict)
%TM_WALLACE Calculate and return the Tm using the Wallace rule.
%
% Tm = 4*C*(G+C) + 2*C*(A+T), with simple handling of some IUPAC ambiguity codes.
% Non-DNA characters are ignored by this method.
%
% Inputs:
%   seq    : sequence (char/string)
%   check  : if true, run validation via local_check (default true)
%   strict : if true, error if ambiguous bases present (default true)
%
% Notes:
%   This MATLAB version includes a placeholder local_check that uppercases
%   the sequence. If you have your own _check logic, replace local_check.
%
% Examples:
%   Tm_Wallace('ACGTTGCAATGCCGTA')  % 48

    if nargin < 3 || isempty(strict), strict = true; end
    if nargin < 2 || isempty(doCheck),  doCheck  = true; end
    if doCheck
        seq = check(seq, 'Tm_Wallace');
    end
    if isstring(seq), seq = char(seq); end
    seq = char(seq);



    seq = upper(seq);

    % Core Wallace rule with IUPAC codes:
    % A,T,W contribute 2 each; C,G,S contribute 4 each
    melting_temp = 2 * (countChar(seq,'A') + countChar(seq,'T') + countChar(seq,'W')) + ...
                   4 * (countChar(seq,'C') + countChar(seq,'G') + countChar(seq,'S'));

    % Intermediate values for ambiguous positions:
    tmp = 3 * (countChar(seq,'K') + countChar(seq,'M') + countChar(seq,'N') + ...
               countChar(seq,'R') + countChar(seq,'Y')) + ...
          (10/3) * (countChar(seq,'B') + countChar(seq,'V')) + ...
          (8/3)  * (countChar(seq,'D') + countChar(seq,'H'));

    if strict && tmp ~= 0
        error("ambiguous bases B, D, H, K, M, N, R, V, Y not allowed when strict=True");
    else
        melting_temp = melting_temp + tmp;
    end
end

function n = countChar(s, ch)
% Count occurrences of character ch in string/char vector s.
    n = sum(s == ch);
end

function melting_temp = Tm_GC(seq, doCheck, strict, valueset, userset, Na, K, Tris, Mg, dNTPs, saltcorr, mismatch)
%TM_GC Return the Tm using empirical formulas based on GC content.
%
% General format:
%   Tm = A + B*(%GC) - C/N + salt_correction - D*(%mismatch)
%
% See the original Biopython docstring for the list of included valuesets.

    if nargin < 12 || isempty(mismatch), mismatch = true; end
    if nargin < 11 || isempty(saltcorr), saltcorr = 0; end
    if nargin < 10 || isempty(dNTPs), dNTPs = 0; end
    if nargin < 9  || isempty(Mg),    Mg    = 0; end
    if nargin < 8  || isempty(Tris),  Tris  = 0; end
    if nargin < 7  || isempty(K),     K     = 0; end
    if nargin < 6  || isempty(Na),    Na    = 50; end
    if nargin < 5, userset = []; end
    if nargin < 4 || isempty(valueset), valueset = 7; end
    if nargin < 3 || isempty(strict), strict = true; end
    if nargin < 2 || isempty(doCheck),  doCheck  = true; end

    if saltcorr == 5
        error("salt-correction method 5 not applicable to Tm_GC");
    end

    if isstring(seq), seq = char(seq); end
    seq = char(seq);

    if doCheck
        seq = check(seq, 'Tm_GC');
    end
    seq = upper(seq);

    if strict && any(ismember(seq, ['K','M','N','R','Y','B','V','D','H']))
        error("ambiguous bases B, D, H, K, M, N, R, V, Y not allowed when 'strict=True'");
    end

    N = length(seq);
    if N == 0
        error("sequence length must be > 0");
    end

    % Ambiguous bases: add expected %GC depending on G+C probability:
    percent_gc = gc_fraction(seq,"weighted") * 100;

    % gc_fraction_weighted counts X as 0.5; adjust if treating X as mismatch
    if mismatch
        percent_gc = percent_gc - countChar(seq,'X') * 50.0 / N;
    end

    % Choose constants and default salt correction for each valueset
    if ~isempty(userset)
        if numel(userset) ~= 4
            error("'userset' must be a 1x4 vector [A B C D]");
        end
        A = userset(1); B = userset(2); C = userset(3); D = userset(4);
    else
        switch valueset
            case 1
                A = 69.3; B = 0.41; C = 650; D = 1;
                saltcorr = 0;
            case 2
                A = 81.5; B = 0.41; C = 675; D = 1;
                saltcorr = 0;
            case 3
                A = 81.5; B = 0.41; C = 675; D = 1;
                saltcorr = 1;
            case 4
                A = 81.5; B = 0.41; C = 500; D = 1;
                saltcorr = 2;
            case 5
                A = 78.0; B = 0.70; C = 500; D = 1;
                saltcorr = 2;
            case 6
                A = 67.0; B = 0.80; C = 500; D = 1;
                saltcorr = 2;
            case 7
                A = 81.5; B = 0.41; C = 600; D = 1;
                saltcorr = 1;
            case 8
                A = 77.1; B = 0.41; C = 528; D = 1;
                saltcorr = 4;
            otherwise
                error("allowed values for parameter 'valueset' are 0-8.");
        end
    end

    melting_temp = A + B * percent_gc - C / N;
    if saltcorr
        melting_temp = melting_temp + salt_correction(Na,K,Tris,Mg,dNTPs,saltcorr,seq);
    end
    if mismatch
        melting_temp = melting_temp - D*countChar(seq,'X')*100/N;
    end
end
function frac = gc_fraction(seq, ambiguous)
%GC_FRACTION  Calculate G+C fraction in seq (0..1).
%
% ambiguous:
%   "remove"   (default) length counts only A,C,T,G,S,W,U; GC counts G,C,S
%   "ignore"             length is full sequence; GC counts G,C,S
%   "weighted"           length is full sequence; ambiguous bases contribute
%                        fractional GC using mean values (IUPAC)
%
% Note: returns 0 for empty (or effectively empty) sequence.

    if nargin < 2 || isempty(ambiguous)
        ambiguous = "remove";
    else
        ambiguous = string(ambiguous);
    end

    if ~ismember(ambiguous, ["weighted","remove","ignore"])
        error("ambiguous value '%s' not recognized", ambiguous);
    end

    if isempty(seq)
        frac = 0;
        return;
    end

    % Normalize to uppercase for case-insensitive counting
    s = upper(char(seq));

    % GC-like symbols: G, C, S (S means G or C)
    gc = countCharSet(s, 'GCS');

    if ambiguous == "remove"
        % length counts only A,T,W,U plus the already-counted G,C,S
        lengthSeq = gc + countCharSet(s, 'ATWU');
    else
        lengthSeq = length(s);
    end

    if ambiguous == "weighted"
        % Mean GC contribution for ambiguous IUPAC bases (Biopython-style)
        weights = struct( ...
            'B', 2/3, ... % C/G/T
            'D', 1/3, ... % A/G/T
            'H', 1/3, ... % A/C/T
            'K', 1/2, ... % G/T
            'M', 1/2, ... % A/C
            'N', 1/2, ... % A/C/G/T
            'R', 1/2, ... % A/G
            'V', 2/3, ... % A/C/G
            'X', 1/2, ... % unknown
            'Y', 1/2  ... % C/T
        );

        ambChars = 'BDHKMNRVXY';
        add = 0;
        for i = 1:length(ambChars)
            ch = ambChars(i);
            add = add + countCharSet(s, ch) * weights.(ch);
        end
        gc = gc + add;
    end

    if lengthSeq == 0
        frac = 0;
    else
        frac = gc / lengthSeq;
    end
end

function n = countCharSet(s, chars)
% Count occurrences in s of any character in chars (chars can be 1+ letters)
    mask = false(1, length(s));
    for k = 1:length(chars)
        mask = mask | (s == chars(k));
    end
    n = sum(mask);
end

function nn = DNA_NN1()
%DNA_NN1 Nearest-neighbor thermodynamic table (Breslauer et al. 1986).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [ 0.0    0.0];
    nn('init_A/T')    = [ 0.0    0.0];
    nn('init_G/C')    = [ 0.0    0.0];
    nn('init_oneG/C') = [ 0.0  -16.8];
    nn('init_allA/T') = [ 0.0  -20.1];
    nn('init_5T/A')   = [ 0.0    0.0];

    nn('sym')   = [ 0.0   -1.3];

    nn('AA/TT') = [ -9.1  -24.0];
    nn('AT/TA') = [ -8.6  -23.9];
    nn('TA/AT') = [ -6.0  -16.9];

    nn('CA/GT') = [ -5.8  -12.9];
    nn('GT/CA') = [ -6.5  -17.3];
    nn('CT/GA') = [ -7.8  -20.8];
    nn('GA/CT') = [ -5.6  -13.5];

    nn('CG/GC') = [-11.9  -27.8];
    nn('GC/CG') = [-11.1  -26.7];
    nn('GG/CC') = [-11.0  -26.6];
end
function nn = DNA_NN2()
%DNA_NN2 Nearest-neighbor thermodynamic table (Sugimoto et al. 1996).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [ 0.6   -9.0];
    nn('init_A/T')    = [ 0.0    0.0];
    nn('init_G/C')    = [ 0.0    0.0];
    nn('init_oneG/C') = [ 0.0    0.0];
    nn('init_allA/T') = [ 0.0    0.0];
    nn('init_5T/A')   = [ 0.0    0.0];

    nn('sym')   = [ 0.0   -1.4];

    nn('AA/TT') = [ -8.0  -21.9];
    nn('AT/TA') = [ -5.6  -15.2];
    nn('TA/AT') = [ -6.6  -18.4];

    nn('CA/GT') = [ -8.2  -21.0];
    nn('GT/CA') = [ -9.4  -25.5];
    nn('CT/GA') = [ -6.6  -16.4];
    nn('GA/CT') = [ -8.8  -23.5];

    nn('CG/GC') = [-11.8  -29.0];
    nn('GC/CG') = [-10.5  -26.4];
    nn('GG/CC') = [-10.9  -28.4];
end

function nn = DNA_NN3()
%DNA_NN3 Nearest-neighbor thermodynamic table (Allawi & SantaLucia 1997).
% Returns a containers.Map mapping string keys -> [dH dS].
    nn = containers.Map('KeyType','char','ValueType','any');
    nn('init')        = [ 0.0   0.0];
    nn('init_A/T')    = [ 2.3   4.1];
    nn('init_G/C')    = [ 0.1  -2.8];
    nn('init_oneG/C') = [ 0.0   0.0];
    nn('init_allA/T') = [ 0.0   0.0];
    nn('init_5T/A')   = [ 0.0   0.0];
    nn('sym')   = [ 0.0  -1.4];
    nn('AA/TT') = [-7.9 -22.2];
    nn('AT/TA') = [-7.2 -20.4];
    nn('TA/AT') = [-7.2 -21.3];
    nn('CA/GT') = [-8.5 -22.7];
    nn('GT/CA') = [-8.4 -22.4];
    nn('CT/GA') = [-7.8 -21.0];
    nn('GA/CT') = [-8.2 -22.2];
    nn('CG/GC') = [-10.6 -27.2];
    nn('GC/CG') = [ -9.8 -24.4];
    nn('GG/CC') = [ -8.0 -19.9];
end
function nn = DNA_NN4()
%DNA_NN4 Nearest-neighbor thermodynamic table (SantaLucia & Hicks 2004).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [0.2  -5.7];
    nn('init_A/T')    = [2.2   6.9];
    nn('init_G/C')    = [0.0   0.0];
    nn('init_oneG/C') = [0.0   0.0];
    nn('init_allA/T') = [0.0   0.0];
    nn('init_5T/A')   = [0.0   0.0];

    nn('sym') = [0.0  -1.4];

    nn('AA/TT') = [-7.6 -21.3];
    nn('AT/TA') = [-7.2 -20.4];
    nn('TA/AT') = [-7.2 -21.3];

    nn('CA/GT') = [-8.5 -22.7];
    nn('GT/CA') = [-8.4 -22.4];
    nn('CT/GA') = [-7.8 -21.0];
    nn('GA/CT') = [-8.2 -22.2];

    nn('CG/GC') = [-10.6 -27.2];
    nn('GC/CG') = [ -9.8 -24.4];
    nn('GG/CC') = [ -8.0 -19.9];
end

function nn = RNA_NN1()
%RNA_NN1 Nearest-neighbor thermodynamic table (Freier et al. 1986).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [0.0 -10.8];
    nn('init_A/T')    = [0.0   0.0];
    nn('init_G/C')    = [0.0   0.0];
    nn('init_oneG/C') = [0.0   0.0];
    nn('init_allA/T') = [0.0   0.0];
    nn('init_5T/A')   = [0.0   0.0];

    nn('sym') = [0.0  -1.4];

    nn('AA/TT') = [ -6.6 -18.4];
    nn('AT/TA') = [ -5.7 -15.5];
    nn('TA/AT') = [ -8.1 -22.6];

    nn('CA/GT') = [-10.5 -27.8];
    nn('GT/CA') = [-10.2 -26.2];
    nn('CT/GA') = [ -7.6 -19.2];
    nn('GA/CT') = [-13.3 -35.5];

    nn('CG/GC') = [ -8.0 -19.4];
    nn('GC/CG') = [-14.2 -34.9];
    nn('GG/CC') = [-12.2 -29.7];
end
function nn = RNA_NN2()
%RNA_NN2 Nearest-neighbor thermodynamic table (Xia et al. 1998).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [3.61  -1.5];
    nn('init_A/T')    = [3.72  10.5];
    nn('init_G/C')    = [0.0    0.0];
    nn('init_oneG/C') = [0.0    0.0];
    nn('init_allA/T') = [0.0    0.0];
    nn('init_5T/A')   = [0.0    0.0];

    nn('sym') = [0.0  -1.4];

    nn('AA/TT') = [ -6.82 -19.0];
    nn('AT/TA') = [ -9.38 -26.7];
    nn('TA/AT') = [ -7.69 -20.5];

    nn('CA/GT') = [-10.44 -26.9];
    nn('GT/CA') = [-11.40 -29.5];
    nn('CT/GA') = [-10.48 -27.1];
    nn('GA/CT') = [-12.44 -32.5];

    nn('CG/GC') = [-10.64 -26.7];
    nn('GC/CG') = [-14.88 -36.9];
    nn('GG/CC') = [-13.39 -32.7];
end
function nn = RNA_NN3()
%RNA_NN3 Nearest-neighbor thermodynamic table (Chen et al. 2012).
% Returns a containers.Map mapping string keys -> [dH dS].

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [6.40   6.99];
    nn('init_A/T')    = [3.85  11.04];
    nn('init_G/C')    = [0.0    0.0];
    nn('init_oneG/C') = [0.0    0.0];
    nn('init_allA/T') = [0.0    0.0];
    nn('init_5T/A')   = [0.0    0.0];

    nn('sym') = [0.0  -1.4];

    nn('AA/TT') = [ -7.09 -19.8];
    nn('AT/TA') = [ -9.11 -25.8];
    nn('TA/AT') = [ -8.50 -22.9];

    nn('CA/GT') = [-11.03 -28.8];
    nn('GT/CA') = [-11.98 -31.3];
    nn('CT/GA') = [-10.90 -28.5];
    nn('GA/CT') = [-13.21 -34.9];

    nn('CG/GC') = [-10.88 -27.4];
    nn('GC/CG') = [-16.04 -40.6];

    nn('GG/CC') = [-14.18 -35.0];
    nn('GT/TG') = [-13.83 -46.9];

    nn('GG/TT') = [-17.82 -56.7];
    nn('AG/TT') = [ -3.96 -11.6];

    nn('TG/AT') = [ -0.96  -1.8];
    nn('TT/AG') = [-10.38 -31.8];
    nn('TG/GT') = [-12.64 -38.9];

    nn('AT/TG') = [ -7.39 -21.0];
    nn('CG/GT') = [ -5.56 -13.9];
    nn('CT/GG') = [ -9.44 -24.7];

    nn('GG/CT') = [ -7.03 -16.8];
    nn('GT/CG') = [-11.09 -28.8];
end

function nn = R_DNA_NN1()
%R_DNA_NN1 Nearest-neighbor thermodynamic table for RNA/DNA hybrids
% (Sugimoto et al. 1995). Returns a containers.Map mapping string keys -> [dH dS].
%
% Note: In the original context, seq should be the RNA sequence.

    nn = containers.Map('KeyType','char','ValueType','any');

    nn('init')        = [1.9  -3.9];
    nn('init_A/T')    = [0.0   0.0];
    nn('init_G/C')    = [0.0   0.0];
    nn('init_oneG/C') = [0.0   0.0];
    nn('init_allA/T') = [0.0   0.0];
    nn('init_5T/A')   = [0.0   0.0];

    nn('sym') = [0.0  0.0];

    nn('TT/AA') = [-11.5 -36.4];
    nn('GT/CA') = [ -7.8 -21.6];
    nn('CT/GA') = [ -7.0 -19.7];

    nn('AT/TA') = [ -8.3 -23.9];
    nn('TG/AC') = [-10.4 -28.4];
    nn('GG/CC') = [-12.8 -31.9];

    nn('CG/GC') = [-16.3 -47.1];
    nn('AG/TC') = [ -9.1 -23.5];
    nn('TC/AG') = [ -8.6 -22.9];

    nn('GC/CG') = [ -8.0 -17.1];
    nn('CC/GG') = [ -9.3 -23.2];
    nn('AC/TG') = [ -5.9 -12.3];

    nn('TA/AT') = [ -7.8 -23.2];
    nn('GA/CT') = [ -5.5 -13.5];
    nn('CA/GT') = [ -9.0 -26.1];

    nn('AA/TT') = [ -7.8 -21.9];
end
function imm = DNA_IMM1()
%DNA_IMM1 Internal mismatch & inosine thermodynamic table (DNA).
% Returns a containers.Map mapping string keys -> [dH dS].

    imm = containers.Map('KeyType','char','ValueType','any');

    imm('AG/TT') = [ 1.0   0.9];
    imm('AT/TG') = [-2.5  -8.3];
    imm('CG/GT') = [-4.1 -11.7];
    imm('CT/GG') = [-2.8  -8.0];
    imm('GG/CT') = [ 3.3  10.4];
    imm('GG/TT') = [ 5.8  16.3];
    imm('GT/CG') = [-4.4 -12.3];
    imm('GT/TG') = [ 4.1   9.5];
    imm('TG/AT') = [-0.1  -1.7];
    imm('TG/GT') = [-1.4  -6.2];
    imm('TT/AG') = [-1.3  -5.3];
    imm('AA/TG') = [-0.6  -2.3];
    imm('AG/TA') = [-0.7  -2.3];
    imm('CA/GG') = [-0.7  -2.3];
    imm('CG/GA') = [-4.0 -13.2];
    imm('GA/CG') = [-0.6  -1.0];
    imm('GG/CA') = [ 0.5   3.2];
    imm('TA/AG') = [ 0.7   0.7];
    imm('TG/AA') = [ 3.0   7.4];

    imm('AC/TT') = [ 0.7   0.2];
    imm('AT/TC') = [-1.2  -6.2];
    imm('CC/GT') = [-0.8  -4.5];
    imm('CT/GC') = [-1.5  -6.1];
    imm('GC/CT') = [ 2.3   5.4];
    imm('GT/CC') = [ 5.2  13.5];
    imm('TC/AT') = [ 1.2   0.7];
    imm('TT/AC') = [ 1.0   0.7];

    imm('AA/TC') = [ 2.3   4.6];
    imm('AC/TA') = [ 5.3  14.6];
    imm('CA/GC') = [ 1.9   3.7];
    imm('CC/GA') = [ 0.6  -0.6];
    imm('GA/CC') = [ 5.2  14.2];
    imm('GC/CA') = [-0.7  -3.8];
    imm('TA/AC') = [ 3.4   8.0];
    imm('TC/AA') = [ 7.6  20.2];

    imm('AA/TA') = [ 1.2   1.7];
    imm('CA/GA') = [-0.9  -4.2];
    imm('GA/CA') = [-2.9  -9.8];
    imm('TA/AA') = [ 4.7  12.9];
    imm('AC/TC') = [ 0.0  -4.4];
    imm('CC/GC') = [-1.5  -7.2];
    imm('GC/CC') = [ 3.6   8.9];
    imm('TC/AC') = [ 6.1  16.4];
    imm('AG/TG') = [-3.1  -9.5];
    imm('CG/GG') = [-4.9 -15.3];
    imm('GG/CG') = [-6.0 -15.8];
    imm('TG/AG') = [ 1.6   3.6];

    imm('AT/TT') = [-2.7 -10.8];
    imm('CT/GT') = [-5.0 -15.8];
    imm('GT/CT') = [-2.2  -8.4];
    imm('TT/AT') = [ 0.2  -1.5];

   imm('AI/TC') = [-8.9  -25.5];
imm('TI/AC') = [-5.9  -17.4];
imm('AC/TI') = [-8.8  -25.4];
imm('TC/AI') = [-4.9  -13.9];
imm('CI/GC') = [-5.4  -13.7];
imm('GI/CC') = [-6.8  -19.1];
imm('CC/GI') = [-8.3  -23.8];
imm('GC/CI') = [-5.0  -12.6];

imm('AI/TA') = [-8.3  -25.0];
imm('TI/AA') = [-3.4  -11.2];
imm('AA/TI') = [-0.7   -2.6];
imm('TA/AI') = [-1.3   -4.6];
imm('CI/GA') = [ 2.6    8.9];
imm('GI/CA') = [-7.8  -21.1];
imm('CA/GI') = [-7.0  -20.0];
imm('GA/CI') = [-7.6  -20.2];

imm('AI/TT') = [ 0.49  -0.7];
imm('TI/AT') = [-6.5  -22.0];
imm('AT/TI') = [-5.6  -18.7];
imm('TT/AI') = [-0.8   -4.3];
imm('CI/GT') = [-1.0   -2.4];
imm('GI/CT') = [-3.5  -10.6];
imm('CT/GI') = [ 0.1   -1.0];
imm('GT/CI') = [-4.3  -12.1];

imm('AI/TG') = [-4.9  -15.8];
imm('TI/AG') = [-1.9   -8.5];
imm('AG/TI') = [ 0.1   -1.8];
imm('TG/AI') = [ 1.0    1.0];
imm('CI/GG') = [ 7.1   21.3];
imm('GI/CG') = [-1.1   -3.2];
imm('CG/GI') = [ 5.8   16.9];
imm('GG/CI') = [-7.6  -22.0];

imm('AI/TI') = [-3.3  -11.9];
imm('TI/AI') = [ 0.1   -2.3];
imm('CI/GI') = [ 1.3    3.0];
imm('GI/CI') = [-0.5   -1.3];
end
function tmm = DNA_TMM1()
%DNA_TMM1 Terminal mismatch thermodynamic table (DNA).
% SantaLucia & Peyret (2001) Patent Application WO 01/94611
% Returns a containers.Map mapping string keys -> [dH dS].

    tmm = containers.Map('KeyType','char','ValueType','any');

    tmm('AA/TA') = [-3.1  -7.8];
    tmm('TA/AA') = [-2.5  -6.3];
    tmm('CA/GA') = [-4.3 -10.7];
    tmm('GA/CA') = [-8.0 -22.5];

    tmm('AC/TC') = [-0.1   0.5];
    tmm('TC/AC') = [-0.7  -1.3];
    tmm('CC/GC') = [-2.1  -5.1];
    tmm('GC/CC') = [-3.9 -10.6];

    tmm('AG/TG') = [-1.1  -2.1];
    tmm('TG/AG') = [-1.1  -2.7];
    tmm('CG/GG') = [-3.8  -9.5];
    tmm('GG/CG') = [-0.7 -19.2];

    tmm('AT/TT') = [-2.4  -6.5];
    tmm('TT/AT') = [-3.2  -8.9];
    tmm('CT/GT') = [-6.1 -16.9];
    tmm('GT/CT') = [-7.4 -21.2];

    tmm('AA/TC') = [-1.6  -4.0];
    tmm('AC/TA') = [-1.8  -3.8];
    tmm('CA/GC') = [-2.6  -5.9];
    tmm('CC/GA') = [-2.7  -6.0];
    tmm('GA/CC') = [-5.0 -13.8];
    tmm('GC/CA') = [-3.2  -7.1];
    tmm('TA/AC') = [-2.3  -5.9];
    tmm('TC/AA') = [-2.7  -7.0];

    tmm('AC/TT') = [-0.9  -1.7];
    tmm('AT/TC') = [-2.3  -6.3];
    tmm('CC/GT') = [-3.2  -8.0];
    tmm('CT/GC') = [-3.9 -10.6];
    tmm('GC/CT') = [-4.9 -13.5];
    tmm('GT/CC') = [-3.0  -7.8];
    tmm('TC/AT') = [-2.5  -6.3];
    tmm('TT/AC') = [-0.7  -1.2];

    tmm('AA/TG') = [-1.9  -4.4];
    tmm('AG/TA') = [-2.5  -5.9];
    tmm('CA/GG') = [-3.9  -9.6];
    tmm('CG/GA') = [-6.0 -15.5];
    tmm('GA/CG') = [-4.3 -11.1];
    tmm('GG/CA') = [-4.6 -11.4];
    tmm('TA/AG') = [-2.0  -4.7];
    tmm('TG/AA') = [-2.4  -5.8];

    tmm('AG/TT') = [-3.2  -8.7];
    tmm('AT/TG') = [-3.5  -9.4];
    tmm('CG/GT') = [-3.8  -9.0];
    tmm('CT/GG') = [-6.6 -18.7];
    tmm('GG/CT') = [-5.7 -15.9];
    tmm('GT/CG') = [-5.9 -16.1];
    tmm('TG/AT') = [-3.9 -10.5];
    tmm('TT/AG') = [-3.6  -9.8];
end

function de = DNA_DE1()
%DNA_DE1 Dangling ends thermodynamic table (DNA).
% Bommarito et al. (2000), Nucleic Acids Res 28: 1929-1934
% Returns a containers.Map mapping string keys -> [dH dS].

    de = containers.Map('KeyType','char','ValueType','any');

    de('AA/.T') = [ 0.2   2.3];
    de('AC/.G') = [-6.3 -17.1];
    de('AG/.C') = [-3.7 -10.0];
    de('AT/.A') = [-2.9  -7.6];

    de('CA/.T') = [ 0.6   3.3];
    de('CC/.G') = [-4.4 -12.6];
    de('CG/.C') = [-4.0 -11.9];
    de('CT/.A') = [-4.1 -13.0];

    de('GA/.T') = [-1.1  -1.6];
    de('GC/.G') = [-5.1 -14.0];
    de('GG/.C') = [-3.9 -10.9];
    de('GT/.A') = [-4.2 -15.0];

    de('TA/.T') = [-6.9 -20.0];
    de('TC/.G') = [-4.0 -10.9];
    de('TG/.C') = [-4.9 -13.8];
    de('TT/.A') = [-0.2  -0.5];

    de('.A/AT') = [-0.7  -0.8];
    de('.C/AG') = [-2.1  -3.9];
    de('.G/AC') = [-5.9 -16.5];
    de('.T/AA') = [-0.5  -1.1];

    de('.A/CT') = [ 4.4  14.9];
    de('.C/CG') = [-0.2  -0.1];
    de('.G/CC') = [-2.6  -7.4];
    de('.T/CA') = [ 4.7  14.2];

    de('.A/GT') = [-1.6  -3.6];
    de('.C/GG') = [-3.9 -11.2];
    de('.G/GC') = [-3.2 -10.4];
    de('.T/GA') = [-4.1 -13.1];

    de('.A/TT') = [ 2.9  10.4];
    de('.C/TG') = [-4.4 -13.1];
    de('.G/TC') = [-5.2 -15.0];
    de('.T/TA') = [-3.8 -12.6];
end

function de = RNA_DE1()
%RNA_DE1 Dangling ends thermodynamic table (RNA).
% Turner & Mathews (2010), Nucleic Acids Res 38: D280-D282
% Returns a containers.Map mapping string keys -> [dH dS].

    de = containers.Map('KeyType','char','ValueType','any');

    de('.T/AA') = [-4.9  -13.2];
    de('.T/CA') = [-0.9   -1.3];
    de('.T/GA') = [-5.5  -15.1];
    de('.T/TA') = [-2.3   -5.5];

    de('.G/AC') = [-9.0  -23.5];
    de('.G/CC') = [-4.1  -10.6];
    de('.G/GC') = [-8.6  -22.2];
    de('.G/TC') = [-7.5  -20.31];

    de('.C/AG') = [-7.4  -20.3];
    de('.C/CG') = [-2.8   -7.7];
    de('.C/GG') = [-6.4  -16.4];
    de('.C/TG') = [-3.6   -9.7];

    de('.T/AG') = [-4.9  -13.2];
    de('.T/CG') = [-0.9   -1.3];
    de('.T/GG') = [-5.5  -15.1];
    de('.T/TG') = [-2.3   -5.5];

    de('.A/AT') = [-5.7  -16.1];
    de('.A/CT') = [-0.7   -1.9];
    de('.A/GT') = [-5.8  -16.4];
    de('.A/TT') = [-2.2   -6.8];

    de('.G/AT') = [-5.7  -16.1];
    de('.G/CT') = [-0.7   -1.9];
    de('.G/GT') = [-5.8  -16.4];
    de('.G/TT') = [-2.2   -6.8];

    de('AT/.A') = [-0.5   -0.6];
    de('CT/.A') = [ 6.9   22.6];
    de('GT/.A') = [ 0.6    2.6];
    de('TT/.A') = [ 0.6    2.6];

    de('AG/.C') = [-1.6   -4.5];
    de('CG/.C') = [ 0.7    3.2];
    de('GG/.C') = [-4.6  -14.8];
    de('TG/.C') = [-0.4   -1.3];

    de('AC/.G') = [-2.4   -6.1];
    de('CC/.G') = [ 3.3   11.6];
    de('GC/.G') = [ 0.8    3.2];
    de('TC/.G') = [-1.4   -4.2];

    de('AT/.G') = [-0.5   -0.6];
    de('CT/.G') = [ 6.9   22.6];
    de('GT/.G') = [ 0.6    2.6];
    de('TT/.G') = [ 0.6    2.6];

    de('AA/.T') = [ 1.6    6.1];
    de('CA/.T') = [ 2.2    8.1];
    de('GA/.T') = [ 0.7    3.5];
    de('TA/.T') = [ 3.1   10.6];

    de('AG/.T') = [ 1.6    6.1];
    de('CG/.T') = [ 2.2    8.1];
    de('GG/.T') = [ 0.7    3.5];
    de('TG/.T') = [ 3.1   10.6];
end