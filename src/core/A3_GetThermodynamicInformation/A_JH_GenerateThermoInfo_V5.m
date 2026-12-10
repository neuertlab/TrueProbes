function [Kb_Match,Kon,Koff,dHeq_Match,dSeq_Match,dHf_Match,dSf_Match,dHr_Match,dSr_Match,dCpeq_Match,dHon_eq,dSon_eq,dHon_f,dSon_f,dHon_r,dSon_r,dCpon_eq,Tm_on,Tm_Match,TranscendentalTm_on_With_Cp,TranscendentalTm_MatchWith_Cp,Nbp_on,Nbp_Match,GCFraction_on,GCFraction_Match] = A_JH_GenerateThermoInfo_V5(probes,gene_table,TranscriptName,settings)
% This Function takes probe sequences for on/off-target duplexes in in blast table
% and computes binding energy and rates associated with off-target and on-targets
BitScore_Function = @(L,K,S0) (L*S0-log(K))/log(2);
useGather = 0;
RV = @(x) (seqrcomplement(x));
skip = 1; 
N_methods = 8;
N_methods2 = 3;
N_methods3 = 9;
kb = 0.001987204259;%boltzman constant
T_hybrid = settings.HybridizationTemperature;
SaltConcentration = settings.SaltConcentration;
PrimerConcentration = settings.PrimerConcentration;
RemoveMisMatches = settings.RemoveMisMatches;
chromosome_ID = settings.chromosome_IDs;
transcript_ID = settings.transcript_IDs;
most_recent_num_local = settings.num_parpool_local;
designerName = settings.designerName;
FolderRootName = settings.FolderRootName;
probeBatchSize = settings.BLASTbatchSize;
targetBatchSize = settings.TargetBatchSize;
minHomologySize = settings.MinHomologySearchTargetSize;
maxExpectValue = settings.MaxExpectValue;
minBitScore = settings.MinBitScore;
[Lambda, Kappa] = Lookup_blastn_ScoreParameters(settings);
numP = size(probes,1);
isGeneTableEmpty = isempty(gene_table);
%% Identify location of on-target DNA and RNA molecules in list of DNA/RNA molecules
if (iscell(chromosome_ID))
    chromosome_IDon = cell(1,length(chromosome_ID));
    for v = 1:length(chromosome_ID)
        chromosome_IDon{v} = chromosome_ID{v};
    end
else
    chromosome_IDon{1} = chromosome_ID;
end
if (iscell(transcript_ID))
    transcript_IDon = cell(1,length(transcript_ID));
    for v = 1:length(transcript_ID)
        transcript_IDon{v} = transcript_ID{v};
    end
else
    transcript_IDon{1} = transcript_ID;
end
if (and(strcmp(settings.referenceType,"ENSEMBL"),max(double(contains(extractBefore(transcript_IDon,' '),'ENS')))==0))
    chromosome_IDon_temp = extractBefore(chromosome_IDon,' ');
    transcript_IDon_temp = extractBefore(transcript_IDon,' ');
else
    chromosome_IDon_temp = extractBefore(chromosome_IDon,'.');
    transcript_IDon_temp = extractBefore(transcript_IDon,'.');
    if (sum(ismissing(chromosome_IDon_temp))>0)
        chromosome_IDon_temp(ismissing(chromosome_IDon_temp)) = extractBefore(chromosome_IDon(ismissing(chromosome_IDon_temp)),' ');
    end
    if (sum(ismissing(transcript_IDon_temp))>0)
        transcript_IDon_temp(ismissing(transcript_IDon_temp)) = extractBefore(transcript_IDon(ismissing(transcript_IDon_temp)),' ');
    end
end
chromosome_IDon = chromosome_IDon_temp;clear chromosome_IDon_temp
transcript_IDon = transcript_IDon_temp;clear transcript_IDon_temp
%% Getting Probe Sequences from reverse complement of tile sequences

pi_seq = cell(1,numP);
for i=1:numP
    pi_seq{i} = RV(probes{i,2});
end
N_Probes = numP;
N_Batches = ceil(N_Probes/probeBatchSize);
R = mod(N_Probes,probeBatchSize);
Batch = cell(1,N_Batches);
if (R==0)
    for k = 1:N_Batches
        Batch{k} = probeBatchSize*(k-1)+1:probeBatchSize*k;
    end
else
    for k = 1:N_Batches-1
        Batch{k} = probeBatchSize*(k-1)+1:probeBatchSize*k;
    end
    Batch{N_Batches} = probeBatchSize*(N_Batches-1)+1:probeBatchSize*(N_Batches-1)+R;
end
if ~isGeneTableEmpty
    gene_table = sortrows(gene_table,[7 6],'ascend');
    gene_table = gene_table(gene_table.Match>=minHomologySize,:);
    gene_table = gene_table(gene_table.Expect<=maxExpectValue,:);
    gene_table = gene_table(BitScore_Function(Lambda,Kappa,gene_table.Score)>=minBitScore,:);  
    MinusStrandedHits = find(contains(gene_table.Strand,'Minus'));
    gene_table_NamesZ = convertCharsToStrings(gene_table.Name);
    contains_RNA = find(ismember(gene_table_NamesZ,settings.RNAdbParser));clear gene_table_NamesZ
    RNA_MissedFilteredHits = intersect(MinusStrandedHits,contains_RNA);clear contains_RNA
    gene_table = gene_table(setdiff(1:size(gene_table,1),RNA_MissedFilteredHits),:);clear RNA_MissedFilteredHits
    gene_table.Ax = min(gene_table.SubjectIndices,[],2);
    gene_table.Bx = max(gene_table.SubjectIndices,[],2);
    gene_table = sortrows(gene_table,[7 13],'ascend');
else
    [gene_struct_table,gene_table] = A4_GenerateGeneTableIndex(settings,gene_table);
    gene_table.TargetAlignment = gene_struct_table.('TargetAlignment');
    gene_table.ProbeAlignment = gene_struct_table.('ProbeAlignment');     
    clear gene_struct_table
end
if (settings.UseFlankingInfo)
    if (isfile(strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')))%save flanking sequence file if it does not exist already
        load([strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')],'probetarget_flanking_info');%save flanking sequence file if it does not exist already
        gene_table(:,'Alignment') = array2table(arrayfun(@(n) strcat(probetarget_flanking_info.ProbeRevCompSequence_5primeTo3prime{n}',newline,'|',newline,probetarget_flanking_info.TargetSequence_5primeTo3prime{n}')',1:size(probetarget_flanking_info,1),'Un',0)');
    end
end
%either have seperate outpit fro mismatches, or switch to using flanking sequences if those files exist, thne add step to remove mismatches
NamesZ = gene_table.Name;
ProbeNumZ = gene_table.ProbeNum;
MatchZ = gene_table.Match;
[Names, ~, NamesZ_ID] = unique(NamesZ);
Names = convertCharsToStrings(Names);
if (and(strcmp(settings.referenceType,"ENSEMBL"),max(double(contains(extractBefore(Names,' '),'ENS')))==0))
    uniNames = extractBefore(Names,' ');
else
    uniNames = extractBefore(Names,'.');
    if (sum(ismissing(uniNames))>0)
        uniNames(ismissing(uniNames)) = extractBefore(Names(ismissing(uniNames)),' ');
    end
end


NamesZ_ID = uint32(NamesZ_ID);clear NamesZ

% ============================================================
% Process only UNIQUE names.
% ============================================================
if strcmp(settings.referenceType,"ENSEMBL") && ~any(contains(extractBefore(Names,' '),'ENS'))
    uniNames = extractBefore(Names,' ');
else
    uniNames = extractBefore(Names,'.');
    missingIdx = ismissing(uniNames);
    if any(missingIdx)
        uniNames(missingIdx) = extractBefore(Names(missingIdx),' ');
    end
end
NamesZ_ID_List = parallel.pool.Constant(NamesZ_ID);
uniNames_List = parallel.pool.Constant(uniNames); clear uniNames
numNames = length(Names); clear Names



% m = matfile('gene_table.mat');
% 
% idx = 1:100000;
% 
% T = table( ...
%     m.Score(idx), ...
%     m.Expect(idx), ...
%     m.Strand(idx), ...
%     ...
% );
% ds = parquetDatastore(mergedParquet);
% T = tall(ds);
% 
% % ---- Filtering ----
% T = T(T.Match >= settings.MinHomologySearchTargetSize,:);
% 
% MinusStrandedHits = contains(T.Strand,'Minus');
% contains_RNA = ismember(T.Name, settings.RNAdbParser);
% 
% T = T(~(MinusStrandedHits & contains_RNA),:);
% 
% % ---- Ax/Bx calculation using split columns ----
% T.Ax = min([T.SubjectStart, T.SubjectEnd],[],2);
% T.Bx = max([T.SubjectStart, T.SubjectEnd],[],2);
% 
% % ---- Sort using column NAMES (not numeric positions) ----
% T = sortrows(T, {'Match','SubjectStart'});
% 
% Filtered = gather(T);


%% Check if output file already exists
try
    if (settings.clusterStatus == 1)
        task_ID = getenv('SLURM_ARRAY_TASK_ID');
        if (isempty(task_ID))
            task_ID = 0;
        else
            task_ID = double(string(task_ID));
        end
        sleepRate = sum(1:task_ID);
        pause(5*sleepRate)
    end
catch
end
if (settings.clusterStatus)
    most_recent_num = double(string(getenv('SLURM_JOB_CPUS_PER_NODE')));
else
    most_recent_num = most_recent_num_local;
end
calcOnOff = 0;
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end
if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat']))
    calcOnOff = 1;
end

if (calcOnOff)
    fprintf("Get List of Unique Probe and Target Alignment Sequences")
    fprintf('\n')
    fprintf('\n')
    %gets sequences of probe and target in blast records
    if ~isGeneTableEmpty || settings.UseFlankingInfo
        targetMatch = arrayfun(@(x) strrep(gene_table.Alignment{x}(3,:),'-','N'),1:size(gene_table,1),'UniformOutput',false);%slow not so slow
        probeMatch = arrayfun(@(x) seqrcomplement(strrep(gene_table.Alignment{x}(1,:),'-','N')),1:size(gene_table,1),'UniformOutput',false);%slow
    else
        targetMatch = arrayfun(@(x) strrep(gene_table.TargetAlignment{x},'-','N'),1:size(gene_table,1),'UniformOutput',false);%slow not so slow
        probeMatch = arrayfun(@(x) seqrcomplement(strrep(gene_table.ProbeAlignment{x},'-','N')),1:size(gene_table,1),'UniformOutput',false);%slow
    end
    clear gene_table
    %probeMatch is reverse complement
    %N is to deal with insertions in alignment matches, that 
    %Find Unique Pairs  (Do Mapping and Reverse Mapping)
    CalcDictionary = unique([targetMatch(:)' probeMatch(:)']);
    CalcDict2 = convertCharsToStrings(CalcDictionary);%1xN string
    indices = 1:length(CalcDict2);
    idMap = dictionary(CalcDict2,indices);
    CalcPairs(:,1) = idMap(targetMatch);
    CalcPairs(:,2) = idMap(probeMatch);
    uniqueCalcPairs = unique(CalcPairs,'rows');
    targetMatch_Unique = {CalcDictionary{uniqueCalcPairs(:,1)}};
    targetMatch_Unique_Constant = parallel.pool.Constant(targetMatch_Unique);clear targetMatch_Unique
  
    probeMatch_Unique = {CalcDictionary{uniqueCalcPairs(:,2)}};
    probeMatch_Unique_Constant = parallel.pool.Constant(probeMatch_Unique);clear probeMatch_Unique


    clear CalcDictionary CalcDict2 idMap indices
    %Re-Map Energies to non-unique sites
    %Unique_to_Original = @(x) find(strcmpi(targetMatch_Unique{x},targetMatch).*strcmpi(probeMatch_Unique{x},probeMatch));  
    sequence_duplexes_thermo_generator_struct_Multi = struct();
    sequence_duplexes_thermo_generator_struct_Multi.Model{1} = F_NearestNeighbors_Parser_V2('Bres86','src/thirdparty/VarGibbs-4.1/P-BS86.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{2}  = F_NearestNeighbors_Parser_V2('Sant96','src/thirdparty/VarGibbs-4.1/AOP-SL96.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{3}  = F_NearestNeighbors_Parser_V2('Sant98','src/thirdparty/VarGibbs-4.1/AOP-SL98.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{4}   = F_NearestNeighbors_Parser_V2('Sugi96','src/thirdparty/VarGibbs-4.1/P-SG96.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{5}   = F_NearestNeighbors_Parser_V2('Sant04','src/thirdparty/VarGibbs-4.1/P-SL04.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{6}   = F_NearestNeighbors_Parser_V2('Allawi97','src/thirdparty/VarGibbs-4.1/P-AL97.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{7}   = F_NearestNeighbors_Parser_V2('Rejali21','src/thirdparty/VarGibbs-4.1/AOP-RJ21KE.par',[]);
    sequence_duplexes_thermo_generator_struct_Multi.Model{8}   = F_NearestNeighbors_Parser_V2('Martins24','src/thirdparty/VarGibbs-4.1/AOP-OW04-69.par','src/thirdparty/VarGibbs-4.1/AOP-MM-60.par');
    sequence_duplexes_thermo_generator_struct_Multi.Model{9}   = F_NearestNeighbors_Parser_V2('Rissone25','src/thirdparty/VarGibbs-4.1/AOP-PR25.par',[]);
    
    sequence_duplexes_thermo_generator_structure = struct2table([sequence_duplexes_thermo_generator_struct_Multi.Model{:}]);


    Kon = zeros(numP,N_methods);
    dHon_eq = zeros(numP,N_methods);
    dSon_eq = zeros(numP,N_methods);
    dCpon_eq = zeros(numP,N_methods);
    dHon_f = zeros(numP,N_methods2);
    dSon_f = zeros(numP,N_methods2);
    dHon_r = zeros(numP,N_methods2);
    dSon_r = zeros(numP,N_methods2);
    TranscendentalTm_on_With_Cp = zeros(numP,N_methods);
    Tm_on = zeros(numP,N_methods3);
    Nbp_on = zeros(numP,1);
    GCFraction_on = zeros(numP,1);
    try
        n_cores = double(string(getenv('SLURM_JOB_CPUS_PER_NODE')));
        p = parpool(n_cores);
        %p.IdleTimeout = Inf;
        spmd
            warning('off','all')
        end
    catch
        %p = parpool;
        %p.IdleTimeout = Inf;
    end
    fprintf("Compute On-Target Binding Affinity for All Probes")
    fprintf('\n')
    fprintf('\n')
    wb = parwaitbar(numP,'WaitMessage', 'Computing');
    parfor i=1:numP
        pause(0.1);
        [temp_dHeq{i}, temp_dSeq{i}, temp_dGeq{i}, ...
            temp_dHf{i}, temp_dSf{i}, ~, ...
            temp_dHr{i}, temp_dSr{i}, ~,temp_dCpeq{i},temp_Tm{i},temp_Tm_NonZeroCp{i},temp_Nbp{i},temp_GCFraction{i}] = F_DeltaGibson_V3(lower(pi_seq{i}),seqrcomplement(lower(pi_seq{i})),SaltConcentration,T_hybrid,PrimerConcentration,sequence_duplexes_thermo_generator_structure);
        dHon_eq(i,:) = temp_dHeq{i};
        dSon_eq(i,:) = temp_dSeq{i};
        dHon_f(i,:) = temp_dHf{i};
        dSon_f(i,:) = temp_dSf{i};
        dHon_r(i,:) = temp_dHr{i};
        dSon_r(i,:) = temp_dSr{i};
        dCpon_eq(i,:) = temp_dCpeq{i};
        Tm_on(i,:) = temp_Tm{i};
        TranscendentalTm_on_With_Cp(i,:) = temp_Tm_NonZeroCp{i};
        Kon(i,:) = exp(-temp_dGeq{i}/(kb*(T_hybrid+273.15))); %Keq rates on-Target binding
        Nbp_on(i) = temp_Nbp{i};
        GCFraction_on(i) = temp_GCFraction{i};
        temp_dHeq{i} = [];
        temp_dSeq{i} = [];
        temp_dGeq{i} = [];
        temp_dHf{i} = [];
        temp_dSf{i} = [];
        temp_dHr{i} = [];
        temp_dSr{i} = [];
        temp_dCpeq{i} = [];
        temp_Tm{i} = [];
        temp_Tm_NonZeroCp{i} = [];
        temp_Nbp{i} = [];
        temp_GCFraction{i} = [];
        progress(wb);
    end
    wb.delete();
    fprintf('\n')
    fprintf('\n')
    clear temp_dHeq temp_dSeq temp_dGeq temp_dHf temp_dSf temp_dHr temp_dSr temp_dCpeq temp_Tm
    %compute binding thermodynamic/kinetic information for on-target hits parallelized
    calcMatch = 0;
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']))
        calcMatch = 1;
    end
    if (calcMatch)%check if temp file exists
        N_uniqueCalcPairsBatches = ceil(size(uniqueCalcPairs,1)/targetBatchSize);
        R = mod(size(uniqueCalcPairs,1),targetBatchSize);
        Batch_uniqueCalcPairs = cell(1,N_uniqueCalcPairsBatches);
        if (R==0)
            for k = 1:N_uniqueCalcPairsBatches
                Batch_uniqueCalcPairs{k} = [targetBatchSize*(k-1)+1:targetBatchSize*k];
            end
        else
            for k = 1:N_uniqueCalcPairsBatches-1
                Batch_uniqueCalcPairs{k} = [targetBatchSize*(k-1)+1:targetBatchSize*k];
            end
            Batch_uniqueCalcPairs{N_uniqueCalcPairsBatches} = [targetBatchSize*(N_uniqueCalcPairsBatches-1)+1:targetBatchSize*(N_uniqueCalcPairsBatches-1)+R];
        end
        Batch_uniqueCalcPairs_Constant = parallel.pool.Constant(Batch_uniqueCalcPairs);
        ResultsExist = zeros(1,N_uniqueCalcPairsBatches);
        ResultsDate = cell(1,N_uniqueCalcPairsBatches);
        fprintf("Check if probe batch gibbs free energy files exist")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(N_uniqueCalcPairsBatches,'WaitMessage', 'Checking');
        parfor i = 1:N_uniqueCalcPairsBatches
            if (isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(i) '.mat']))%check if temp file exists
                d = dir([FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(i) '.mat']);
                if (d.bytes>0)%check size greater than zero
                    ResultsExist(i) = 1;
                end
                ResultsDate{i} = datetime(d.date);
            end
            progress(wb);
        end
        wb.delete();
        fprintf('\n')
        fprintf('\n')
        Results_NotMade = find(ResultsExist==0);
        Results_Made = find(ResultsExist==1);
        %Sort get most recent ResultsMade GeneHitsMade and GeneHitsTable Made and add to probe_check_list
        if (length(Results_Made)<=most_recent_num)
            results_check1 = Results_Made;
        else
            Results_RecentMade_Dates(:,1) = ResultsDate(Results_Made);
            Results_RecentMade_Dates(:,2) = num2cell(Results_Made);
            Results_RecentMade_Dates = table2timetable(cell2table(Results_RecentMade_Dates));
            Results_RecentMade_Dates = sortrows(Results_RecentMade_Dates,1,'descend');
            Results_RecentMade_Dates.Properties.VariableNames = {'ID'};
            results_check1 = Results_RecentMade_Dates.ID(1:most_recent_num).';
            clear Results_RecentMade_Dates
        end
        batch_nums_to_check = union(Results_NotMade,results_check1);
        %PARTIALLY SAVED compute binding thermodynamic/kinetic information for unique off-target hit sequences parallelized
        if (~isempty(batch_nums_to_check))
            fprintf("Computing Binding Affinity for Batches of Unique Probe Target Sequence Pairs")
            fprintf('\n')
            fprintf('\n')
            wb = parwaitbar(length(batch_nums_to_check),'WaitMessage','Computing');
            parfor v = 1:length(batch_nums_to_check)
                pause(0.1)
                temp_indx{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                temp_GibsonInfo{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dHeq{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dSeq{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dGeq{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dHf{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dSf{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dHr{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dSr{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_dCpeq{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_Tm{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_Tm_NonZeroCp{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_Np{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                uniquePair_temp_GCFraction{v} = cell(1,length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}));
                for w = 1:length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)})
                    [uniquePair_temp_dHeq{v}{w}, uniquePair_temp_dSeq{v}{w}, uniquePair_temp_dGeq{v}{w}, ...
                        uniquePair_temp_dHf{v}{w}, uniquePair_temp_dSf{v}{w}, ~, ...
                        uniquePair_temp_dHr{v}{w}, uniquePair_temp_dSr{v}{w}, ~,uniquePair_temp_dCpeq{v}{w},uniquePair_temp_Tm{v}{w},uniquePair_temp_Tm_NonZeroCp{v}{w},uniquePair_temp_Np{v}{w},uniquePair_temp_GCFraction{v}{w}] = ...
                        F_DeltaGibson_V3(targetMatch_Unique_Constant.Value{Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}(w)},probeMatch_Unique_Constant.Value{Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}(w)},SaltConcentration,T_hybrid,PrimerConcentration,sequence_duplexes_thermo_generator_structure);
                    temp_indx{v}{w}= find(strcmpi(targetMatch_Unique_Constant.Value{Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}(w)},targetMatch).*strcmpi(probeMatch_Unique_Constant.Value{Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check(v)}(w)},probeMatch));
                    temp_GibsonInfo{v}{w} = {temp_indx{v}{w};...
                        uniquePair_temp_dGeq{v}{w};...
                        uniquePair_temp_dHeq{v}{w}';...
                        uniquePair_temp_dSeq{v}{w}';...
                        uniquePair_temp_dHf{v}{w}';...
                        uniquePair_temp_dSf{v}{w}';...
                        uniquePair_temp_dHr{v}{w}';...
                        uniquePair_temp_dSr{v}{w}';...
                        uniquePair_temp_Tm{v}{w}';...
                        uniquePair_temp_Tm_NonZeroCp{v}{w}';...
                        uniquePair_temp_dCpeq{v}{w}';...
                        uniquePair_temp_Np{v}{w};...
                        uniquePair_temp_GCFraction{v}{w}};
                end
                parsave_partial_delta_gibson([FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(batch_nums_to_check(v)) '.mat'],temp_GibsonInfo{v})
                temp_indx{v} = [];
                uniquePair_temp_dHeq{v} = [];
                uniquePair_temp_dSeq{v} = [];
                uniquePair_temp_dGeq{v} = [];
                uniquePair_temp_dHf{v} = [];
                uniquePair_temp_dSf{v} = [];
                uniquePair_temp_dHr{v} = [];
                uniquePair_temp_dSr{v} = [];
                uniquePair_temp_dCpeq{v} = [];
                uniquePair_temp_Tm{v} = [];
                uniquePair_temp_Tm_NonZeroCp{v} = [];
                uniquePair_temp_Nbp{v} = [];
                uniquePair_temp_GCFraction{v} = [];
                progress(wb);
            end
            wb.delete();
            fprintf('\n')
            fprintf('\n')
        end
        clear temp_indx uniquePair_temp_dHeq uniquePair_temp_dSeq uniquePair_temp_dGeq uniquePair_temp_dHf uniquePair_temp_dSf
        clear uniquePair_temp_dHr uniquePair_temp_dSr uniquePair_temp_dCpeq uniquePair_temp_Tm temp_GibsonInfo
        Kb_Match = zeros(length(targetMatch),N_methods);
        dHeq_Match = zeros(length(targetMatch),N_methods);
        dSeq_Match = zeros(length(targetMatch),N_methods);
        dCpeq_Match = zeros(length(targetMatch),N_methods);
        dHf_Match = zeros(length(targetMatch),N_methods2);
        dSf_Match = zeros(length(targetMatch),N_methods2);
        dHr_Match = zeros(length(targetMatch),N_methods2);
        dSr_Match = zeros(length(targetMatch),N_methods2);
        TranscendentalTm_MatchWith_Cp = zeros(length(targetMatch),N_methods);
        Tm_Match = zeros(length(targetMatch),N_methods3);
        Nbp_Match = zeros(length(targetMatch),1);
        GCFraction_Match = zeros(length(targetMatch),1);
        fprintf("Aggregating probe target batch thermodynamic information")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(N_uniqueCalcPairsBatches,'WaitMessage','Aggregating');
        for v = 1:N_uniqueCalcPairsBatches
            if isfile([settings.FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(v) '.mat'])
                load([settings.FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(v) '.mat'],'partial_delta_gibson_tmp');
                for w = 1:length(Batch_uniqueCalcPairs{v})
                    Kb_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(exp(-partial_delta_gibson_tmp{w}{2}'/(kb*(T_hybrid+273.15))),[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dHeq_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{3},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dSeq_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{4},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dHf_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{5},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dSf_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{6},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dHr_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{7},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dSr_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{8},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    Tm_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{9}',[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    TranscendentalTm_MatchWith_Cp(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{10},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    dCpeq_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{11},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    Nbp_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{12},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                    GCFraction_Match(partial_delta_gibson_tmp{w}{1},:) = repmat(partial_delta_gibson_tmp{w}{13},[length(partial_delta_gibson_tmp{w}{1}) 1]);
                end
                clear partial_delta_gibson_tmp
            end
            progress(wb);
        end
        wb.delete();
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat'],'dHon_f','dHon_r','dHon_eq','dHeq_Match','dHf_Match','dHr_Match','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat'],'dSon_f','dSon_r','dSon_eq','dSeq_Match','dSf_Match','dSr_Match','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat'],'Tm_on','Tm_Match','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TranscendentalTmInfo' settings.designerName '.mat'],'TranscendentalTm_on_With_Cp','TranscendentalTm_MatchWith_Cp','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat'],'dCpon_eq','dCpeq_Match','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' designerName '.mat'],'-mat','Nbp_on','Nbp_Match','GCFraction_on','GCFraction_Match','-v7.3');
        end
        if ~(isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']) && isValidMatFile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat']))
            save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat'],'Kb_Match','-v7.3');
        end
        fprintf('\n')
        fprintf('\n')
        fprintf("Deleting temporary gibbs energy files")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(N_uniqueCalcPairsBatches,'WaitMessage', 'Deleting');
        parfor i = 1:N_uniqueCalcPairsBatches
            if exist([FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(i) '.mat'],'file')        %delete temp mat file if already exists
                delete([FolderRootName filesep '(' TranscriptName ')' designerName '_deltaGibsonInfo_batch' num2str(i) '.mat'])
            end
            progress(wb);
        end
        wb.delete();
    else

    end
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat'],'Kb_Match');
    if (~isfile([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat']))%check if temp file exists
        ResultsExist_OnOff_1D = zeros(1,N_Batches);
        ResultsDate_OnOff_1D = cell(1,N_Batches);
        fprintf('\n')
        fprintf('\n')
        fprintf("Check if on/off-target thermo batch files exist")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(N_Batches,'WaitMessage', 'Checking');
        parfor i = 1:N_Batches
            if (isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(i) '.mat']))%check if temp file exists
                d = dir([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(i) '.mat']);
                if (d.bytes>0)%check size greater than zero
                    ResultsExist_OnOff_1D(i) = 1;
                end
                ResultsDate_OnOff_1D{i} = datetime(d.date);
            end
            progress(wb);
        end
        wb.delete();
        fprintf('\n')
        fprintf('\n')
        Results_NotMade_OnOff_1D = find(ResultsExist_OnOff_1D ==0);
        Results_Made_OnOff_1D = find(ResultsExist_OnOff_1D ==1);
        %Sort get most recent ResultsMade GeneHitsMade and GeneHitsTable Made and add to probe_check_list
        if (length(Results_Made_OnOff_1D)<=most_recent_num)
            results_check1_OnOff_1D = Results_Made_OnOff_1D;
        else
            Results_RecentMade_Dates_OnOff_1D(:,1) = ResultsDate_OnOff_1D(Results_Made_OnOff_1D);
            Results_RecentMade_Dates_OnOff_1D(:,2) = num2cell(Results_Made_OnOff_1D);
            Results_RecentMade_Dates_OnOff_1D  = table2timetable(cell2table(Results_RecentMade_Dates_OnOff_1D));
            Results_RecentMade_Dates_OnOff_1D  = sortrows(Results_RecentMade_Dates_OnOff_1D,1,'descend');
            Results_RecentMade_Dates_OnOff_1D.Properties.VariableNames = {'ID'};
            results_check1_OnOff_1D = Results_RecentMade_Dates_OnOff_1D .ID(1:most_recent_num).';
            clear Results_RecentMade_Dates_OnOff_1D
        end
        batch_nums_to_check_OnOff_1D = union(Results_NotMade_OnOff_1D,results_check1_OnOff_1D);
        %build structure with on/off-target binding by each target in blast results.

%         indices = 1:length(uniNames);
%         idMap2 = dictionary(uniNames',indices);
%         if (and(strcmp(settings.referenceType,"ENSEMBL"),max(double(contains(extractBefore(Names,' '),'ENS')))==0))
%             uniNamesZ = extractBefore(NamesZ,' ');
%         else
%             uniNamesZ = extractBefore(NamesZ,'.');
%             if (sum(ismissing(uniNamesZ))>0)
%                 uniNamesZ(ismissing(uniNamesZ)) = extractBefore(NamesZ(ismissing(uniNamesZ)),' ');
%             end
%         end
%         probes_List = parallel.pool.Constant(probes);
%         idMap2_List = parallel.pool.Constant(idMap2);
%         uniNames_List = parallel.pool.Constant(uniNames);
%         uniNamesZ_List = parallel.pool.Constant(uniNamesZ);
%         NamesZ_List = parallel.pool.Constant(NamesZ);
%         Batch_List = parallel.pool.Constant(Batch);
%         %build structure with on/off-target binding by each target in blast results.
%         fprintf("Computing 1D Probe Batch On/Off-Target affinity index values")
%         fprintf('\n')
%         fprintf('\n')
%         wb = parwaitbar(length(batch_nums_to_check_OnOff_1D),'WaitMessage', 'Computing');
%         parfor v=1:length(batch_nums_to_check_OnOff_1D)
%             pause(0.1);
%             temp_on_off{v} = cell(1,length(Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}));
%             for w = 1:length(Batch_List.Value{batch_nums_to_check_OnOff_1D(v)})
%                 %p = Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}(w);
%                 IDy = find(ProbeNumZ==Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}(w));%add step to remove Off-target from chromosome
%                 IDs = find(MatchZ<length(probes_List.Value{Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}(w),2}));
%                 IDf = find(MatchZ==length(probes_List.Value{Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}(w),2}));
%                 Indx_OFF = intersect(IDy,IDs);
%                 Indx_ON = intersect(IDy,IDf);%contains off hits
%                 NamesZ_OFF = NamesZ_List.Value(Indx_OFF);
%                 trimmed_NamesZ_OFF = extractBefore(NamesZ_OFF,'.');
%                 if (sum(ismissing(trimmed_NamesZ_OFF))>0)
%                     trimmed_NamesZ_OFF(ismissing(trimmed_NamesZ_OFF)) = extractBefore(NamesZ_OFF(ismissing(NamesZ_OFF)),' ');
%                 end
%                 Names_OFF = unique(trimmed_NamesZ_OFF);
%                 NamesZ_ON = NamesZ_List.Value(Indx_ON);
%                 trimmed_NamesZ_ON = extractBefore(NamesZ_ON,'.');
%                 if (sum(ismissing(trimmed_NamesZ_ON))>0)
%                     trimmed_NamesZ_ON(ismissing(trimmed_NamesZ_ON)) = extractBefore(NamesZ_ON(ismissing(trimmed_NamesZ_ON)),' ');
%                 end
%                 Names_ON = unique(trimmed_NamesZ_ON);
%                 Names_p = union(Names_OFF,Names_ON);
%                 OFF_uniNamesZ =  uniNamesZ_List.Value(Indx_OFF);
%                 ON_uniNamesZ =  uniNamesZ_List.Value(Indx_ON);
%                 IDon_temp = idMap2_List.Value(Names_ON);
%                 IDoff_temp = idMap2_List.Value(Names_OFF);
%                 actual_IDon_DNA = cell2mat(arrayfun(@(x) strcmp(Names_ON{x},chromosome_IDon),1:size(Names_ON,1),'UniformOutput',false));
%                 actual_IDon_RNA = cell2mat(arrayfun(@(x) strcmp(Names_ON{x},transcript_IDon),1:size(Names_ON,1),'UniformOutput',false));
%                 actual_IDon = find(actual_IDon_DNA+actual_IDon_RNA>0);
%                 false_IDon = find(actual_IDon_DNA+actual_IDon_RNA==0);
%                 IDon = IDon_temp(actual_IDon);
%                 IDoff = union(IDoff_temp,IDon_temp(false_IDon));
%                 IDshared = intersect(IDon,IDoff);
%                 SharedName = {uniNames_List.Value{IDshared}};
%                 falseNames = Names_ON(false_IDon);
%                 Indx_ON_False = Indx_ON(find(cell2mat(arrayfun(@(x) sum(strcmp(falseNames,ON_uniNamesZ(x))),1:length(ON_uniNamesZ),'Un',0))>0));
%                 t1_vector = arrayfun(@(t) find(strcmp(uniNames,Names_p{t}))',1:length(Names_p),'Un',0);
%                 Index_OFF1_vector = arrayfun(@(t) Indx_OFF(find(strcmp(OFF_uniNamesZ,Names_p{t})))',1:length(Names_p),'Un',0);
%                 Index_OFF2_vector = arrayfun(@(t) Indx_ON_False(find(strcmp(falseNames,Names_p{t})))',1:length(Names_p),'Un',0);
%                 temp_on_off{v}{w} = {Names_p, IDshared,ON_uniNamesZ,SharedName,Indx_ON,t1_vector,Index_OFF1_vector,Index_OFF2_vector};
%             end
%             parsave_partial_on_off([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(batch_nums_to_check_OnOff_1D(v)) '.mat'],temp_on_off{v});
%             temp_on_off{v} = [];
%             progress(wb);
%         end
%         wb.delete();
%         fprintf('\n')
%         fprintf('\n')
%         fprintf("Aggregating 1D On/Off-Target Simple affinity index values")
%         fprintf('\n')
%         fprintf('\n')

        fprintf("Computing 1D Probe Batch On/Off-Target affinity index values")
        fprintf('\n')
        fprintf('\n')
        probes_List = parallel.pool.Constant(probes);
        wb = parwaitbar(length(batch_nums_to_check_OnOff_1D),'WaitMessage', 'Computing');
        parfor v=1:length(batch_nums_to_check_OnOff_1D)
            pause(0.1);
            temp_on_off{v} = cell(1,length(Batch_List.Value{batch_nums_to_check_OnOff_1D(v)}));
            batchNum = batch_nums_to_check_OnOff_1D(v);
            for w = 1:length(Batch_uniqueCalcPairs_Constant.Value{batch_nums_to_check_OnOff_1D(v)})
                probeNum = Batch_uniqueCalcPairs_Constant.Value{batchNum}(w);
                probeLength = length(probes_List.Value{probeNum,2});
                Indx_OFF = find(ProbeNumZ == probeNum & MatchZ < probeLength);
                Indx_ON = find(ProbeNumZ == probeNum & MatchZ == probeLength);
                %% ============================================================
                % One integer name ID PER HIT
                % =============================================================
                OFF_IDs = NamesZ_ID_List.Value(Indx_OFF);
                ON_IDs  = NamesZ_ID_List.Value(Indx_ON);
                %% Unique names represented by OFF and ON hits
                Names_OFF_ID = unique(OFF_IDs);
                Names_ON_ID  = unique(ON_IDs);
                Names_p_ID = union(Names_OFF_ID,Names_ON_ID);
                %% ============================================================
                % Determine which ON names are actual targets
                % This is one of the few places where we still need strings.
                % =============================================================
                Names_ON = uniNames_List.Value(Names_ON_ID);
                actual_IDon_DNA = strcmp(Names_ON,chromosome_IDon);
                actual_IDon_RNA = strcmp(Names_ON,transcript_IDon);
                actualMask = actual_IDon_DNA | actual_IDon_RNA;
                IDon = Names_ON_ID(actualMask);
                falseNames_ID = Names_ON_ID(~actualMask);
                IDoff = union(Names_OFF_ID,falseNames_ID);
                IDshared = intersect(IDon,IDoff);
                %% ============================================================
                % Identify individual ON hits that are actually false targets
                % =============================================================
                falseMask = ismember(ON_IDs,falseNames_ID);
                Indx_ON_False = Indx_ON(falseMask);
                ON_False_IDs  = ON_IDs(falseMask);
                %% ============================================================
                % Build OFF index vectors numerically
                % =============================================================
                Index_OFF1_vector = arrayfun(@(id) Indx_OFF(OFF_IDs == id)', Names_p_ID, 'UniformOutput',false)';
                Index_OFF2_vector = arrayfun(@(id) Indx_ON_False(ON_False_IDs == id)', Names_p_ID,'UniformOutput',false)';
                temp_on_off{v}{w} = {Names_p_ID, IDshared,ON_IDs,Indx_ON,Index_OFF1_vector,Index_OFF2_vector};
            end
            fname = fullfile(thermoInfo_FileDataStoreFolder ,strcat('(', TranscriptName, ')', designerName, '_OnOffInfo_batch', num2str(batchNum), '.mat'))
            parsave_partial_on_off(fname,temp_on_off{v});
            progress(wb);
        end
        wb.delete();
        fprintf('\n')
        fprintf('\n')
    
    fprintf("Aggregating 1D On/Off-Target Simple affinity index values")
    fprintf('\n')
    fprintf('\n')

    % Koff = [];
    % if (skip==0)
    % Koff = cell(1,N_Batches);
    % Kb_Match_List = parallel.pool.Constant(Kb_Match);
    % set(0, 'RecursionLimit', 10*N_Batches);
    % wb = parwaitbar(N_Batches,'WaitMessage', 'Aggregating');
    % parfor v=1:N_Batches
    %     pause(0.1);
    %     if isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(v) '.mat'])
    %         partial_on_off_tmp = load([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(v) '.mat']).partial_on_off_tmp;
    %         Koff{v} = ndSparse.build([length(Batch{v}) length(Names) N_methods],0);
    %         for w = 1:length(Batch{v})
    %             Names_p = partial_on_off_tmp{w}{1};
    %             IDshared = partial_on_off_tmp{w}{2};
    %             ON_uniNamesZ = partial_on_off_tmp{w}{3};
    %             SharedName = partial_on_off_tmp{w}{4};
    %             Indx_ON = partial_on_off_tmp{w}{5};
    %             t1_vector = partial_on_off_tmp{w}{6};
    %             Index_OFF1_vector = partial_on_off_tmp{w}{7};
    %             Index_OFF2_vector = partial_on_off_tmp{w}{8};
    %             if (isempty(IDshared))
    %                 Koff{v}(w,cell2mat(t1_vector(1:length(Names_p))),:) = CATnWrapper(arrayfun(@(t) sum(Kb_Match_List.Value(Index_OFF1_vector{t},:),1),1:length(Names_p),'Un',0),1);
    %             else
    %                 is_shared = cell2mat(arrayfun(@(t) ~ismember(Names_p{t},uniNames(IDshared)),1:length(Names_p),'Un',0));
    %                 t_shared = find(is_shared);
    %                 t_not_shared = find(is_shared==0);
    %                 if (~isempty(t_shared))
    %                     Koff{v}(w,cell2mat(t1_vector(t_shared)),:) = CATnWrapper(arrayfun(@(t) sum(Kb_Match_List.Value(Index_OFF1_vector{t},:),1)+sum(Kb_Match_List.Value(Index_OFF2_vector{t},:),1),t_shared,'Un',0),1);
    %                 end
    %                 if (~isempty(t_not_shared))
    %                     Indx_OFF_3 = Indx_ON(find(cell2mat(arrayfun(@(x) sum(strcmp(ON_uniNamesZ,SharedName(x))),1:length(SharedName),'Un',0))>0));
    %                     % remove first ON event for not shared
    %                     if (length(Indx_OFF_3)>1)
    %                         Indx_OFF_3 = Indx_OFF_3(2:end);
    %                         Koff{v}(w,cell2mat(t1_vector(t_not_shared)),:) = CATnWrapper(arrayfun(@(t) sum(Kb_Match_List.Value(Index_OFF1_vector{t},:),1)+sum(Kb_Match_List.Value(Index_OFF2_vector{t},:),1),t_not_shared,'Un',0),1)+sum(Kb_Match_List.Value(Indx_OFF_3,:),1);
    %                     else
    %                         Koff{v}(w,cell2mat(t1_vector(t_not_shared)),:) = CATnWrapper(arrayfun(@(t) sum(Kb_Match_List.Value(Index_OFF1_vector{t},:),1)+sum(Kb_Match_List.Value(Index_OFF2_vector{t},:),1),t_not_shared,'Un',0),1);
    %                     end
    %                 end
    %             end
    %         end
    %     end
    %     progress(wb);
    % end
    % wb.delete();
    % Koff = CATnWrapper(Koff,1);
    % end
    %save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat'],'Kon','Koff','Kb_Match','-v7.3');
    Koff_Coords = cell(1,N_Batches);
    Koff_Vals = cell(1,N_Batches);
    Kb_Match_file = fullfile(settings.FolderRootName, ['(' TranscriptName ')_' settings.rootName  '_dKbInfo' settings.designerName '.mat']);
    Kb_Match_List = parallel.pool.Constant(@() loadKbMatch(Kb_Match_file));
    wb = parwaitbar(N_Batches,'WaitMessage', 'Aggregating');
    parfor v=1:N_Batches
        KbFile = matfile(Kb_Match_file);
        ProbeNums = Batch_List.Value{v};
        fname = fullfile(thermoInfo_FileDataStoreFolder ,strcat('(', TranscriptName, ')', designerName, '_OnOffInfo_batch', num2str(v), '.mat'));
        if isfile(fname)
            partial_on_off_tmp = load(fname).partial_on_off_tmp;
            nW = length(Batch_List.Value{v});
            W_List = cell(1,nW);
            Names_p_ID_List = cell(1,nW);
            HasShared_List     = cell(1,nW);
            IsIDShared_List    = cell(1,nW);
            OFF1_sizes = cell(1,nW);
            OFF2_sizes = cell(1,nW);
            OFF1_flat = cell(1,nW);
            OFF2_flat = cell(1,nW);
            OFF3_flat = cell(1,nW);
            for w = 1:nW
                Names_p_ID        = partial_on_off_tmp{w}{1};
                IDshared          = partial_on_off_tmp{w}{2};
                ON_IDs            = partial_on_off_tmp{w}{3};
                Indx_ON           = partial_on_off_tmp{w}{4};
                Index_OFF1_vector = partial_on_off_tmp{w}{5};
                Index_OFF2_vector = partial_on_off_tmp{w}{6};
                W_List{w} = repmat(w,numel(Names_p_ID),1);
                Names_p_ID_List{w} = Names_p_ID(:);
                HasShared_List{w} = repmat(~isempty(IDshared), numel(Names_p_ID),1);
                IsIDShared_List{w} = ismember(Names_p_ID(:),IDshared);
                % ==========================================================
                % OFF1
                % ==========================================================
                OFF1_sizes{w} = cellfun(@numel,Index_OFF1_vector(:));
                OFF1_flat{w} = [Index_OFF1_vector{:}];
                % ==========================================================
                % OFF2
                % ==========================================================
                OFF2_sizes{w} = cellfun(@numel,Index_OFF2_vector(:));
                OFF2_flat{w} = [Index_OFF2_vector{:}];
                % ==========================================================
                % OFF3
                % ==========================================================
                if ~isempty(IDshared)
                    sharedPresent = ismember(IDshared,ON_IDs);
                    Indx_OFF_3 = Indx_ON(sharedPresent);
                    if numel(Indx_OFF_3) > 1
                        Indx_OFF_3 = Indx_OFF_3(2:end);
                    else
                        Indx_OFF_3 = [];
                    end
                else
                    Indx_OFF_3 = [];
                end
                OFF3_flat{w} = Indx_OFF_3(:).';
            end
            allWList = vertcat(W_List{:});
            allNames_p_ID = vertcat(Names_p_ID_List{:});
            allHasShared = vertcat(HasShared_List{:});
            allIsIDShared = vertcat(IsIDShared_List{:});
            allOFF1_sizes = vertcat(OFF1_sizes{:});
            allOFF2_sizes = vertcat(OFF2_sizes{:});
            allOFF3_sizes = cellfun(@numel,OFF3_flat).';
            OFF1_all = [OFF1_flat{:}];
            OFF2_all = [OFF2_flat{:}];
            OFF3_all = [OFF3_flat{:}];
            nOFF1 = numel(OFF1_all);
            nOFF2 = numel(OFF2_all);
            nOFF3 = numel(OFF3_all);
            nGroups = numel(allWList);
            allKbRows = [OFF1_all(:);OFF2_all(:);OFF3_all(:)];
            [requiredRows,~,requiredRows_ic] = unique(allKbRows);
            OFF1_local_all = requiredRows_ic(1:nOFF1);
            OFF2_local_all = requiredRows_ic(nOFF1 + (1:nOFF2));
            OFF3_local_all = requiredRows_ic(nOFF1 + nOFF2 + (1:nOFF3));
            sharedGroups = find(allIsIDShared);
            nPars = N_methods;
            Kb_batch = zeros(numel(requiredRows),nPars);
            %[ReadRows,AssignmentValueIdx,ReadValueIdx] = getMatfileReadRanges(requiredRows,maxGap,maxExpansion);
            %nReadGroups = numel(ReadRows);
            Read_struct = getMatfileReadRangesCompact(requiredRows,maxGap,maxExpansion);
            nReadGroups = size(Read_struct.FirstRow,1);
            for l = 1:nReadGroups
                %temp = KbFile.Kb_Match(ReadRows{l},:);
                %Kb_batch(AssignmentValueIdx{l},:) = temp(ReadValueIdx{l},:);
                assignmentValueIdx = Read_struct.FirstRequiredIdx(l,1):Read_struct.LastRequiredIdx(l,1);
                readRows = Read_struct.FirstRow(l,1):Read_struct.LastRow(l,1);
                readValueIdx = requiredRows(assignmentValueIdx) - Read_struct.FirstRow(l,1) + 1;
                temp = KbFile.Kb_Match(readRows,:);
                Kb_batch(assignmentValueIdx,:) = temp(readValueIdx,:);
            end
            if  ~useGather
                Index_OFF1_vectorLocal = mat2cell(OFF1_local_all(:), allOFF1_sizes(:), 1);
                Index_OFF2_vectorLocal = mat2cell(OFF2_local_all(:), allOFF2_sizes(:), 1);
                Index_OFF3_vectorLocal = mat2cell(OFF3_local_all(:), allOFF3_sizes(:), 1);
                OFF1_sum_exact = zeros(nGroups,nPars);
                OFF2_sum_exact = zeros(nGroups,nPars);
                OFF3_sum_exact = zeros(nW,nPars);
                for gki = 1:nGroups
                    OFF1_sum_exact(gki,:) = sum(Kb_batch(Index_OFF1_vectorLocal{gki},:),1);
                    OFF2_sum_exact(gki,:) = sum(Kb_batch(Index_OFF2_vectorLocal{gki},:),1);
                end
                for wj = 1:nW
                    OFF3_sum_exact(wj,:) = sum(Kb_batch(Index_OFF3_vectorLocal{wj},:),1);
                end
                KoffValues = OFF1_sum_exact;
                KoffValues(allHasShared,:) = KoffValues(allHasShared,:) + OFF2_sum_exact(allHasShared,:);
                sharedGroups = find(allIsIDShared);
                KoffValues(sharedGroups,:) = KoffValues(sharedGroups,:) + OFF3_sum_exact(allWList(sharedGroups),:);
            else
                OFF1_group = repelem((1:nGroups)', allOFF1_sizes);
                OFF2_group = repelem((1:nGroups)', allOFF2_sizes);
                OFF3_group = repelem((1:nW)', allOFF3_sizes);
                keepOFF2 = allHasShared(OFF2_group);
                Overall_group_OFF2 = OFF2_group(keepOFF2);
                Overall_local_OFF2 = OFF2_local_all(keepOFF2);
                OFF3_dest_group = cell(numel(sharedGroups),1);
                OFF3_dest_local = cell(numel(sharedGroups),1);
                for k = 1:numel(sharedGroups)
                    gk = sharedGroups(k);
                    wk = allWList(gk);
                    idx = (OFF3_group == wk);
                    OFF3_dest_group{k} = repmat(gk,sum(idx),1);
                    OFF3_dest_local{k} = OFF3_local_all(idx);
                end
                Overall_group_OFF3 = vertcat(OFF3_dest_group{:});
                Overall_local_OFF3 = vertcat(OFF3_dest_local{:});          
                overall_group = [OFF1_group(:);Overall_group_OFF2(:);Overall_group_OFF3(:)];
                overall_local = [OFF1_local_all(:);Overall_local_OFF2(:);Overall_local_OFF3(:)];
                S = sparse(overall_group, overall_local, 1, nGroups, size(Kb_batch,1));
                KoffValues = S*Kb_batch;
            end
            d1 = double(ProbeNums(allWList(:)));
            d1 = d1(:);
            d2 = double(allNames_p_ID(:));
            val = reshape(KoffValues.',[],1);
            CoordsPTM = [repelem(d1,nPars),repelem(d2,nPars),repmat((1:nPars)',numel(allWList),1)]; 
            keep = (val ~= 0);
            Koff_Coords{v} = CoordsPTM(keep,:);
            Koff_Vals{v} = val(keep);
        end
        progress(wb);
    end
    wb.delete();
    Koff_Coords = CATnWrapper(Koff_Coords,1);
    Koff_Values = CATnWrapper(Koff_Vals,1);
    Koff = ndSparse.build(Koff_Coords,Koff_Values,[size(probes,1) numNames length(EquilibriumThermodynamic_MainPars)]);
    
    Kb_Match = Kb_Match_List.Value;
    save([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat'],'Kon','Koff','Kb_Match','-v7.3');
    fprintf('\n')
    fprintf('\n')
    else
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat'],'Kon','Koff');
    end
    % fprintf('\n')
    % fprintf('\n')
    % fprintf("Deleting temporary 1D On/Off-Target Simple affinity index value files")
    % fprintf('\n')
    % fprintf('\n')
    % wb = parwaitbar(N_Batches,'WaitMessage','Deleting');
    % parfor i = 1:N_Batches
    %     if exist([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(i) '.mat'],'file')        %delete temp mat file if already exists
    %         delete([FolderRootName filesep '(' TranscriptName ')' designerName '_OnOffInfo_batch' num2str(i) '.mat'])
    %     end
    %     progress(wb);
    % end
    % wb.delete();
    % fprintf('\n')
    % fprintf('\n')
else 
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dHInfo' settings.designerName '.mat'],'dHon_f','dHon_r','dHon_eq','dHeq_Match','dHf_Match','dHr_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dSInfo' settings.designerName '.mat'],'dSon_f','dSon_r','dSon_eq','dSeq_Match','dSf_Match','dSr_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_TmInfo' settings.designerName '.mat'],'Tm_on','Tm_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dCpInfo' settings.designerName '.mat'],'dCpon_eq','dCpeq_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_BasePairInfo' designerName '.mat'],'-mat','Nbp_on','Nbp_Match','GCFraction_on','GCFraction_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_dKbInfo' settings.designerName '.mat'],'Kb_Match');
    load([settings.FolderRootName filesep '(' TranscriptName ')_' settings.rootName '_Tm' num2str(settings.HybridizationTemperature) '_OnOffThermoInfo' settings.designerName '.mat'],'Kon','Koff');
   
end
end
