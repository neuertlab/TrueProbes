 function Tm = SantaLuciaNearestNeighbor_MF(intSeq,parameters)
        if nargin < 2
            parameters.monovalentSalt = 0.3;
            parameters.probeConc = 5e-9;
        end
        % Return the enthalpy and entropy associated with each nearest
        % neighbor pair in the sequence
        % dG = TRDesigner.SantaLuciaNearestNeighbor(intSeq)
        
        % -------------------------------------------------------------------------
        % Coerce sequence format  
        % -------------------------------------------------------------------------
        if ischar(intSeq)
            intSeq = int8(nt2int(intSeq)) - 1;
        end
        
        % -------------------------------------------------------------------------
        % Initialize dG: dG(1,:) is the enthalpy (kcal/mol); dG(2,:) is the entropy (cal/(mol K) 
        % -------------------------------------------------------------------------
        dG = zeros(2, length(intSeq)-1); % nan is a not valid flag
        
        % -------------------------------------------------------------------------
        % Assign terms: AA = 1, AC = 2, ... CA = 5 ... TT = 16
        % -------------------------------------------------------------------------
        nnID = 4*intSeq(1:(end-1)) + intSeq(2:end) + 1; % Convert pairs to index
        % AC -> 4*0 + 1 + 1= 2; CA = 4*1 + 0 + 1 = 5
        isValid = intSeq(1:(end-1)) <= 3 & intSeq(2:end) <= 3 & ...
            intSeq(1:(end-1)) >= 0 & intSeq(2:end) >=0 ; % Check for ambiguious nucleotides

        % -------------------------------------------------------------------------
        % Nearest neighbor H and S from Santa Lucia Jr and Hicks, Annu.
        % Rev. Biomol. Struct. 2004 33:415-40. Units of kcal/mol (H) or
        % cal/(mol K) (S).
        % -------------------------------------------------------------------------
        H = [-7.6 -8.4 -7.8 -7.2 -8.5 -8.0 -10.6 -7.8 ...   % AA/TT GT/CA CT/GA AT/TA CA/GT GG/CC CG/GC CT/GA
            -8.2 -9.8 -8.0 -8.4 -7.2 -8.2 -8.5 -7.6];       % GA/CT GC/CG GG/CC GT/CA TA/AT GA/CT CA/GT AA/TT
        S = [-21.3 -22.4 -21.0 -20.4 -22.7 -19.9 -27.2 -21.0 ...    % AA/TT GT/CA CT/GA AT/TA CA/GT GG/CC CG/GC CT/GA
            -22.2 -24.4 -19.9 -22.4 -21.3 -22.2 -22.7 -21.3];       % GA/CT GC/CG GG/CC GT/CA TA/AT GA/CT CA/GT AA/TT
        % Note the different values for AA/TT from Santa Lucia Jr PNAS 1998

        % -------------------------------------------------------------------------
        % Nearest neighbour H and S from Santa Lucia Jr, PNAS 95, 1460-65
        % (1998)
        % -------------------------------------------------------------------------
%         H = [-7.9 -8.4 -7.8 -7.2 -8.5 -8.0 -10.6 -7.8 ...   % AA/TT GT/CA CT/GA AT/TA CA/GT GG/CC CG/GC CT/GA
%             -8.2 -9.8 -8.0 -8.4 -7.2 -8.2 -8.5 -7.6];       % GA/CT GC/CG GG/CC GT/CA TA/AT GA/CT CA/GT AA/TT
%         S = [-22.2 -22.4 -21.0 -20.4 -22.7 -19.9 -27.2 -21.0 ...    % AA/TT GT/CA CT/GA AT/TA CA/GT GG/CC CG/GC CT/GA
%             -22.2 -24.4 -19.9 -22.4 -21.3 -22.2 -22.7 -21.3];       % GA/CT GC/CG GG/CC GT/CA TA/AT GA/CT CA/GT AA/TT
        
        % -------------------------------------------------------------------------
        % Define dG
        % -------------------------------------------------------------------------
        dG(1,isValid) = H(nnID(isValid));
        dG(2,isValid) = S(nnID(isValid));      
        len = length(intSeq);
        H = filter(ones(1, len-1), 1, dG(1,:)); % len-1 nn per sequence of len
        S = filter(ones(1, len-1), 1, dG(2,:));
        H = H((len-1):end);
        S = S((len-1):end);

        % Determine ends
        fivePrimeAT = intSeq(1:(end-len+1)) == 0 | intSeq(1:(end-len+1)) == 3;
        threePrimeAT = intSeq(len:end) == 0 | intSeq(len:end) == 3;

        % Add end corrections
        H = H + 0.2 + 2.2*fivePrimeAT + 2.2*threePrimeAT;
        S = S + -5.7 + 6.9*fivePrimeAT + 6.9*threePrimeAT;

        % Apply salt correction
        S = S + 0.368*(len-1)*log(parameters.monovalentSalt);

        % Calculate Tm in C
        Tm = H*1000 ./ (S + 1.9872 * log(parameters.probeConc)) - 273.15;
    end