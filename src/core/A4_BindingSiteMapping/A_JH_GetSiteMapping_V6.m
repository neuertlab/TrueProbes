function [Kb_mod,Kb_Complement,DoesProbeBindSite2,Num_of_Molecule_Sites,MolProbesAtEvents,Mol_ProbesAtEventsID,nascentInfo,dHeq_mod,dSeq_mod,dHf_mod,dSf_mod,dHr_mod,dSr_mod,Tm_mod,Tm_Transcendental_mod,dCp_mod,Nbp_mod,GCFraction_mod,dHeq_Complement,dSeq_Complement,dHf_Complement,dSf_Complement,dHr_Complement,dSr_Complement,dCp_Complement,Nbp_Complement,GCFraction_Complement] = A_JH_GetSiteMapping_V6(probes,settings,gene_table,Kb_Match,dHeq_Match,dSeq_Match,dHf_Match,dSf_Match,dHr_Match,dSr_Match,dCpeq_Match,Tm_Match,TranscendentalTm_MatchWith_Cp,Nbp_Match,GCFraction_Match)
%check or update binding sites for DNA to be strand specific i.e.
%distinguish positive or negative strand, and maybe track both seperately
%enabling both to be bound at once, or each site at macro level is on
%either strand i.e. function(Target,Site) -> strand
BitScore_Function = @(L,K,S0) (L*S0-log(K))/log(2);
rowvec = @(x) reshape(x,1,[]);
N_methods = 8;
N_methods2 = 3;
N_methods3 = 9;
load_files = 1;
nascentInfo = [];



kb = 0.001987204259;%boltzman constant
%Jason Hughes code to parsing gene_table to get sites where probes bind
%For RNA, DNA, and complementary binding for double stranded DNA
%Code also computes nascent transcription sites given expression profile
%get sites for on-target DNA, RNA, and Nascent.
%or or getting mapped.
%Also bug in Koff giving off-target score for on-target ID
Lpmin = min(cell2mat(cellfun(@length,probes(:,2),'UniformOutput',false)));
most_recent_num_local = settings.num_parpool_local;
T_hybrid = settings.HybridizationTemperature;
SaltConcentration = settings.SaltConcentration;
PrimerConcentration = settings.PrimerConcentration;
TranscriptName = settings.GeneName;
designerName = settings.designerName;
FolderRootName = settings.FolderRootName;
targetBatchSize = settings.TargetBatchSize;
if (settings.clusterStatus)
    most_recent_num = double(string(getenv('SLURM_JOB_CPUS_PER_NODE')));
else
    most_recent_num = most_recent_num_local;
end
minHomologySize = settings.MinHomologySearchTargetSize;
maxExpectValue = settings.MaxExpectValue;
minBitScore = settings.MinBitScore;
[Lambda, Kappa] = Lookup_blastn_ScoreParameters(settings);
isGeneTableEmpty = isempty(gene_table);
gene_hit_mapping_FileDataStoreFolder = fullfile(settings.FolderRootName, ['(' TranscriptName ')_' settings.rootName '_' settings.designerName '_gene_hit_mapping_FileDataStore']);
if ~exist(gene_hit_mapping_FileDataStoreFolder,'dir')
    mkdir(gene_hit_mapping_FileDataStoreFolder);
end
            pool = gcp('nocreate');
            if ~isempty(pool)
                % Cancel all background evaluations
                cancelAll(pool.FevalQueue);
                % If you strictly must tear down the pool:
                delete(pool);
            end
            if (settings.clusterStatus)
                pc = parcluster(settings.clusterProfile);
                cpus = getenv('SLURM_JOB_CPUS_PER_NODE');
                if isempty(cpus)% Fallback if not running inside a SLURM job
                    parpool(pc);
                else
                    parpool(pc, str2double(cpus));
                end
            else
                parpool('local', settings.num_parpool_local);
            end
            spmd
                warning('off','all')
            end
if ~isGeneTableEmpty
    gene_table = sortrows(gene_table,[7 6],'ascend');
    gene_table = gene_table(gene_table.Match>=settings.MinHomologySearchTargetSize,:);
    gene_table = gene_table(gene_table.Match>=minHomologySize,:);
    gene_table = gene_table(gene_table.Expect<=maxExpectValue,:);
    gene_table = gene_table(BitScore_Function(Lambda,Kappa,gene_table.Score)>=minBitScore,:);
    if (settings.ComputeFlankingInfo && settings.UseFlankingInfo)
        if (isfile(strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')))%save flanking sequence file if it does not exist already
            load([strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')],'probetarget_flanking_info');%save flanking sequence file if it does not exist already
            gene_table(:,'Alignment') = array2table(arrayfun(@(n) strcat(probetarget_flanking_info.ProbeRevCompSequence_5primeTo3prime{n}',newline,'|',newline,probetarget_flanking_info.TargetSequence_5primeTo3prime{n}')',1:size(probetarget_flanking_info,1),'Un',0)');
        end
    end
    MinusStrandedHits = find(contains(gene_table.Strand,'Minus'));
    gene_table_NamesZ = convertCharsToStrings(gene_table.Name);
    contains_RNA = find(ismember(gene_table_NamesZ,settings.RNAdbParser));clear gene_table_NamesZ
    RNA_MissedFilteredHits = intersect(MinusStrandedHits,contains_RNA);clear contains_RNA
    gene_table = gene_table(setdiff(1:size(gene_table,1),RNA_MissedFilteredHits),:);clear RNA_MissedFilteredHits
    gene_table.Ax = min(gene_table.SubjectIndices,[],2);
    gene_table.Bx = max(gene_table.SubjectIndices,[],2);
    gene_table = sortrows(gene_table,[7 13],'ascend');
    GlobalRows = (1:height(gene_table))';
    gene_names = gene_table.Name;
    gene_table_Rn = uint32(GlobalRows);
    EventData = struct();
    EventData.Pn = gene_table.ProbeNum;
    EventData.An = gene_table.Ax;
    EventData.Bn = gene_table.Bx;
    EventData.Sn = double(~contains(gene_table.Strand,'Minus'));
    EventDataList = parallel.pool.Constant(EventData);clear EventData
    [~, ~, gene_table_Name_Identifier] = unique(gene_table.Name);
    gene_table_Name_Identifier = uint32(gene_table_Name_Identifier);
    gene_table_Alignments = gene_table.Alignment;clear gene_table
else
    index_struct_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_hit_index_struct' settings.designerName '.mat']);
    index_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_hit_index_table' settings.designerName '.mat']);
    gene_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_table' settings.designerName '.mat']);
    gene_struct_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_filtered_gene_struct' settings.designerName '.mat']);
    if (isfile(index_struct_Mat))
        gene_names = load(index_struct_Mat).Name;
        gene_table_Rn = load(index_struct_Mat).RowID;
        EventData = struct();
        EventData.Pn = gene_table.ProbeNum;
        EventData.An =  load(index_struct_Mat).Ax;
        EventData.Bn = load(index_struct_Mat).Bx;
        EventData.Sn = load(index_struct_Mat).StrandNum;
        gene_table_Name_Identifier = load(index_struct_Mat).NameIdentifier;
    elseif (isfile(index_Mat))
        IndexTable = load(index_Mat,'IndexTable');
        gene_names = IndexTable.Name;
        gene_table_Rn = IndexTable.RowID;
        EventData = struct();
        EventData.Pn = IndexTable.ProbeNum;
        EventData.An = IndexTable.Ax;
        EventData.Bn = IndexTable.Bx;
        EventData.Sn = IndexTable.StrandNum;
        gene_table_Name_Identifier = IndexTable.NameIdentifier;
        clear IndexTable
    end
    EventDataList = parallel.pool.Constant(EventData);clear EventData
    if (settings.ComputeFlankingInfo && settings.UseFlankingInfo)
        if (isfile(strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')))%save flanking sequence file if it does not exist already
            load([strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')],'probetarget_flanking_info');%save flanking sequence file if it does not exist already
            gene_table_TargetAlignments = arrayfun(@(n) probetarget_flanking_info.TargetSequence_5primeTo3prime{n},1:size(probetarget_flanking_info,1),'Un',0)';
        end
    else
        if (isfile(gene_struct_Mat))
            gene_table_TargetAlignments = load(gene_struct_Mat).TargetAlignment;
        elseif (isfile(gene_Mat))
            gene_struct_table = load(gene_Mat,'gene_struct_table');
            gene_table_TargetAlignments = gene_struct_table.TargetAlignment;
            clear gene_struct_table
        end
    end
    % elseif (bookmarkState.BLASTING.useStreaming)
    %     gene_table_MatFile = fullfile(settings.FolderRootName,['(' settings.GeneName ')_' settings.rootName '_hits_table' settings.designerName '_streamed.mat']);
    %     matfile_gene_table = matfile(gene_table_MatFile);
    %     N = size(matfile_gene_table.Score,1);
    %     gene_table_idx = (1:N)';
    %     valid = matfile_gene_table.Match >= settings.MinHomologySearchTargetSize;
    %     gene_table_idx = gene_table_idx(valid);
    %     Ax = min(matfile_gene_table.SubjectIndices(gene_table_idx,:),[],2);
    %     [~,order] = sortrows([matfile_gene_table.Match(gene_table_idx), Ax]);
    %     gene_table_idx = gene_table_idx(order);
    %     if (settings.UseFlankingInfo)
    %         if (isfile(strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')))%save flanking sequence file if it does not exist already
    %             load([strcat(settings.FolderRootName,filesep,'(',  settings.GeneName ,')_', settings.rootName,'_probetarget_flanking_sequences', settings.designerName,'.mat')],'probetarget_flanking_info');%save flanking sequence file if it does not exist already
    %             matfile_gene_table.Alignment(:,'Alignment') = array2table(arrayfun(@(n) strcat(probetarget_flanking_info.ProbeRevCompSequence_5primeTo3prime{n}',newline,'|',newline,probetarget_flanking_info.TargetSequence_5primeTo3prime{n}')',1:size(probetarget_flanking_info,1),'Un',0)');
    %         end
    %     end
    %     gene_names = matfile_gene_table.Name(gene_table_idx);
    %     gene_table_Ax = matfile_gene_table.Ax(gene_table_idx);
    %     gene_table_Bx = matfile_gene_table.Bx(gene_table_idx);
    %     gene_table_ProbeNum = matfile_gene_table.ProbeNum(gene_table_idx);
    %     gene_table_Alignments = matfile_gene_table.Alignment(gene_table_idx);
    %     clear matfile_gene_table
end
[~,~,grp2] = unique(gene_table_Name_Identifier);clear gene_table_Name_Identifier
lookup_Rn = accumarray(grp2,gene_table_Rn,[],@(x) {x});
lookup_RnEventList = parallel.pool.Constant(lookup_Rn);clear lookup_Rn grp2 gene_table_Rn
[Names, ~, NamesZ_ID] = unique(gene_names);
Names = convertCharsToStrings(Names);
if (and(strcmp(settings.referenceType,"ENSEMBL"),max(double(contains(extractBefore(Names,' '),'ENS')))==0))
    uniNames = extractBefore(Names,' ');
else
    uniNames = extractBefore(Names,'.');
    if (sum(ismissing(uniNames))>0)
        uniNames(ismissing(uniNames)) = extractBefore(Names(ismissing(uniNames)),' ');
    end
end
if (settings.BLASTdna)
    DNA_IDs = find(ismember(Names,settings.DNAdbParser));%IDs
else
    DNA_IDs = [];
end
if (settings.BLASTrna)
    NonDNA_IDs = find(ismember(Names,settings.RNAdbParser));%IDs
else
    NonDNA_IDs =[];
end
numNames = length(Names);

%% Parse Gene_Hits to know which molecules to actually look exp values for.
calcSiteMap = 0;
try
    load([settings.FolderRootName filesep '(' TranscriptName ')_binding_hits_map' settings.designerName '.mat'],'DoesProbeBindSite2','MolN_ProbesAtEvents','Num_of_Molecule_Sites','Mol_ProbesAtEventsID','MolProbesAtEvents')
    calcSiteMap = calcSiteMap + 0;
catch
    calcSiteMap = calcSiteMap + 1;
end
try
    load([settings.FolderRootName filesep '(' TranscriptName ')_Tm' num2str(T_hybrid) '_BindingEnergyMatrix' settings.designerName '.mat'],'Kb_mod')
    load([settings.FolderRootName filesep '(' TranscriptName ')_BindingMatrices' settings.designerName '.mat'],'dHeq_mod','dSeq_mod','dHf_mod','dSf_mod','dHr_mod','dSr_mod','dCp_mod','Tm_mod','Tm_Transcendental_mod')
    load([settings.FolderRootName filesep '(' TranscriptName ')_BasePairMatrices' settings.designerName '.mat'],'Nbp_mod','GCFraction_mod')
    calcSiteMap = calcSiteMap + 0;
catch
    calcSiteMap = calcSiteMap + 1;
end
try
    load([settings.FolderRootName filesep '(' TranscriptName ')_Tm' num2str(T_hybrid) '_BindingEnergyMatrix2' settings.designerName '.mat'],'Kb_Complement')
    load([settings.FolderRootName filesep '(' TranscriptName ')_BindingMatrices2' settings.designerName '.mat'],'dHeq_Complement','dSeq_Complement','dHf_Complement','dSf_Complement','dHr_Complement','dSr_Complement','Tm_Complement','Tm_Transcendental_Complement')
    load([settings.FolderRootName filesep '(' TranscriptName ')_BasePairMatrices2' settings.designerName '.mat'],'Nbp_Complement','GCFraction_Complement')
    calcEnergyMatrix2 = 0;
catch
    calcEnergyMatrix2 = 1;
end

if (calcEnergyMatrix2)
    if ~isGeneTableEmpty
        targetMatch = arrayfun(@(x) strrep(gene_table_Alignments{x}(3,:),'-','N'),1:length(gene_table_Alignments),'UniformOutput',false);%slow not so slow
    else
        targetMatch = arrayfun(@(x) strrep(gene_table_TargetAlignments{x},'-','N'),1:size(gene_table_TargetAlignments,1),'UniformOutput',false);%slow not so slow
    end
end

if (calcSiteMap > 0)
    N_siteMappingBatches = ceil(length(Names)/targetBatchSize);
    R = mod(length(Names),targetBatchSize);
    Batch_siteMapping = cell(1,N_siteMappingBatches);
    if (R==0)
        for k = 1:N_siteMappingBatches
            Batch_siteMapping{k} = targetBatchSize*(k-1)+1:targetBatchSize*k;
        end
    else
        for k = 1:N_siteMappingBatches-1
            Batch_siteMapping{k} = targetBatchSize*(k-1)+1:targetBatchSize*k;
        end
        Batch_siteMapping{N_siteMappingBatches} = targetBatchSize*(N_siteMappingBatches-1)+1:targetBatchSize*(N_siteMappingBatches-1)+R;
    end
    ResultsExist = zeros(1,N_siteMappingBatches);
    ResultsDate = cell(1,N_siteMappingBatches);
    fprintf("Check if probe target batch binding site map files exist")
    fprintf('\n')
    fprintf('\n')
    wb = parwaitbar(N_siteMappingBatches,'WaitMessage','Checking');
    parfor i = 1:N_siteMappingBatches
        if (isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(i) '.mat']))%check if temp file exists
            d = dir([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(i) '.mat']);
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
    MolProbesAtEvents = cell(1,length(Names));
    Mol_ProbesAtEventsID = cell(1,length(Names));
    MolN_ProbesAtEvents = cell(1,length(Names));
    %MolN_SitesBoundaryMax = cell(1,length(Names));
    %MolN_SitesBoundaryMin = cell(1,length(Names));
    Event_Rates_In_Site_at_Target= cell(1,length(Names));
    P_ic_In_Site_at_Target = cell(1,length(Names));
    dHeq_In_Site_at_Target= cell(1,length(Names));
    dSeq_In_Site_at_Target= cell(1,length(Names));
    dCp_In_Site_at_Target= cell(1,length(Names));
    dHf_In_Site_at_Target= cell(1,length(Names));
    dSf_In_Site_at_Target= cell(1,length(Names));
    dHr_In_Site_at_Target= cell(1,length(Names));
    dSr_In_Site_at_Target= cell(1,length(Names));
    Tm_In_Site_at_Target= cell(1,length(Names));
    Nbp_In_Site_at_Target = cell(1,length(Names));
    GCFraction_In_Site_at_Target= cell(1,length(Names));
    %Test Examples
    %An = [1 2 4 6].'; Bn = [3 5 7 9].';  12 23 34 [Works] Sx_o 12 123 23
    %An = [1 2 3 5 6 9 11 13].'; Bn = [3 4 7 8 12 10 14 15].'; 123 345 56 57 78
    %An = [1 2 3 5 6 9 11 13].'; Bn = [3 4 7 8 10 12 14 15].';  123 345 56 67 78
    %An = [1 2 4 5 7 9 12 15].'; Bn = [3 6 8 11 10 13 14 16].'; 12 234 345 456 67 8
    %An = [1 3 5 6 9].'; Bn = [2 4 6 8 10].'; 1 2 34 5
    %An = [1 3 5 7 9].'; Bn = [2 4 6 8 10].'; 1 2 3 4 5
    %An = [1 2 5 8].'; Bn = [3 9 6 10].'; 12 23 24
    %An = [1 6 12 17 22 34 41 51].'; Bn = [9 14 20 25 30 40 49 60].'; 12 23 34 45 6 7 8
    %An = [1 2 3 4 5 6 8 11 15 17].'; Bn = [7 9 10 12 13 14 16 17 18 19].';%123456 234567 45678 789 8910
    %An = [1 2 3 4 5 6 8 12 15 17].'; Bn = [7 9 10 11 13 14 16 17 18 19].';%123456 234567 5678 789 8910
    BLASTrna_status = settings.BLASTrna;
    BLASTdna_status = settings.BLASTdna;
    TargetNameList = parallel.pool.Constant(Names);
    % AnEventList = parallel.pool.Constant(gene_table_Ax);
    % BnEventList = parallel.pool.Constant(gene_table_Bx);
    % PnEventList = parallel.pool.Constant(gene_table_Pn);
    % SnEventList = parallel.pool.Constant(gene_table_Pn);
    % RnEventList = parallel.pool.Constant(gene_table_Rn);
    Kb_Match_List = parallel.pool.Constant(Kb_Match);clear Kb_Match
    dHeq_Match_List = parallel.pool.Constant(dHeq_Match);clear dHeq_Match
    dSeq_Match_List = parallel.pool.Constant(dSeq_Match);clear dSeq_Match
    dCpeq_Match_List = parallel.pool.Constant(dCpeq_Match);clear dCpeq_Match
    dHf_Match_List = parallel.pool.Constant(dHf_Match);clear dHf_Match
    dSf_Match_List = parallel.pool.Constant(dSf_Match);clear dSf_Match
    dHr_Match_List = parallel.pool.Constant(dHr_Match);clear dHr_Match
    dSr_Match_List = parallel.pool.Constant(dSr_Match);clear dSr_Match
    Tm_Match_List = parallel.pool.Constant(Tm_Match);clear Tm_Match
    Tm_Transcendental_Match_List = parallel.pool.Constant(TranscendentalTm_MatchWith_Cp);clear TranscendentalTm_MatchWith_Cp
    Nbp_Match_List = parallel.pool.Constant(Nbp_Match);clear Nbp_Match
    GCFraction_Match_List = parallel.pool.Constant(GCFraction_Match);clear GCFraction_Match
    Batch_siteMapping_Constant = parallel.pool.Constant(Batch_siteMapping);clear Batch_siteMapping
    clear Names
    outName = {'Binding_Group_ID' 'Binding_Run_ID' 'DoesProbeBindSite2_Probe_ID' 'DoesProbeBindSite2_Target_ID' 'DoesProbeBindSite2_Strand_ID' 'DoesProbeBindSite2_Site_ID' ...
        'Row_ID2' 'Ax_ID2' 'Bx_ID2' 'IR_ID2' 'Strand_ID2' 'Probe_ID2' 'Target_ID2' 'Site_ID2' 'Config_ID2' 'Config_ID3' 'Site_ID3' ...
        'New_to_Target' 'New_Site_ID' 'PreSplitSiteList' 'TargetList' 'New_to_Old'  'New_Strand' 'Pair_New' 'Old_to_NewPrimary' 'Old_to_NewPartner' 'OldStrand_to_New_HasMinus' 'OldStrand_to_New_HasPlus'}';

    if (~isempty(batch_nums_to_check))
        fprintf("Generating probe target binding site map in batches:")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(length(batch_nums_to_check),'WaitMessage', 'Mapping');
        parfor w =1:length(batch_nums_to_check)
            pause(0.1);
            out = struct();
            P_ic_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            MolProbesAtEvents{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            MolN_ProbesAtEvents{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            Event_Rates_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dHeq_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dSeq_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dCp_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dHf_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dSf_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dHr_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            dSr_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            Tm_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            Tm_Transcendental_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)})); 
            Nbp_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            GCFraction_In_Site_at_Target{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            partial_binding_site_map_info_tmp{w} = cell(1,length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}));
            for w_sub = 1:length(Batch_siteMapping_Constant.Value{batch_nums_to_check(w)})
                u = Batch_siteMapping_Constant.Value{batch_nums_to_check(w)}(w_sub);
                checkRun = 0;
                isDNA = double(ismember(u,DNA_IDs));
                isRNA = double(ismember(u,NonDNA_IDs));
                if (isRNA == BLASTrna_status)
                    checkRun = 1;
                end
                if (isDNA == BLASTdna_status)
                    checkRun = 1;
                end
                if (checkRun)
                    %rowz = find(strcmp(gene_names,TargetNameList.Value{u}));
                    %Note: Might contain probes with repeats if probe binds site multiple times
                    % Pn = PnEventList.Value(rowz);
                    % Rn = RnEventList.Value(rowz);
                    % An = AnEventList.Value(rowz);
                    % Bn = BnEventList.Value(rowz);
                    % Sn = SnEventList.Value(rowz);
                    [rowz,Pn,An,Bn,Sn] = getEventData(lookup_RnEventList,EventDataList,u);
                    % get unique start and end regions where probes exist
                    Cn = [unique([An Bn]).'];
                    %get all intervals and assign which probes are inside and finds for each unique region
                    % which events on a target are above the bottom end of it and length is below the size of the segment
                    probesInInterval = cell(1,length(Cn));
                    for x = 1:length(Cn)
                        probesInInterval{x} = find(ge(Cn(x)-An,0).*ge(Bn-An,Cn(x)-An)).';
                    end
                    %Gets sites with unique sets of probes
                    charIntervalArray = cellfun(@num2str, probesInInterval,'Un',0);
                    [charIntervalArray_Unique,~,~] = unique(charIntervalArray,'stable');
                    probesInInterval_Unique = cellfun(@str2num,charIntervalArray_Unique,'Un',0);
                    %Lists number of probes binding in a site
                    InInterval_order = cellfun(@length,probesInInterval_Unique);
                    %Gets boundary of probe binding sites
                    InInterval_Cmax = cell2mat(cellfun(@(x) max([An(x).' Bn(x).']),probesInInterval_Unique,'UniformOutput',false));
                    InInterval_Cmin = cell2mat(cellfun(@(x) min([An(x).' Bn(x).']),probesInInterval_Unique,'UniformOutput',false));
                    IsSubSet = ndSparse.build([length(probesInInterval_Unique),length(probesInInterval_Unique)],0);
                    %get list of proposed sites which are a subset of another sites
                    points_belowMax = find(InInterval_order<max(InInterval_order)); %Finds points below maximum size
                    for v = points_belowMax
                        %subset to a larger interval
                        points_req1 = find(InInterval_order>InInterval_order(v));
                        %and contained within that interval
                        %i.e. bounds of subset I within larger set J
                        points_req = points_req1(find(ge(InInterval_Cmax(points_req1),InInterval_Cmax(v)).*ge(InInterval_Cmin(v),InInterval_Cmin(points_req1))));
                        if (~isempty(points_req))
                            IsSubSet(v,points_req) = cell2mat(cellfun(@(x) all(ismember(probesInInterval_Unique{v},x)),{probesInInterval_Unique{points_req}},'UniformOutput',false));
                        end
                    end
                    IsSubSet1D = sum(IsSubSet,2);
                    nonSubset = find(IsSubSet1D==0);
                    %get unique sites without subsets
                    Sx = {probesInInterval_Unique{nonSubset}};
                    Mol_ProbesAtEventsID{w}{w_sub} = cellfun(@(x) rowz(x),Sx,'UniformOutput',false);% or rowz(1:length(An));
                    Kb_Sub = Kb_Match_List.Value(rowz,:);
                    dHeq_Sub = dHeq_Match_List.Value(rowz,:);
                    dSeq_Sub = dSeq_Match_List.Value(rowz,:);
                    dCp_Sub = dCpeq_Match_List.Value(rowz,:);
                    dHf_Sub = dHf_Match_List.Value(rowz,:);
                    dSf_Sub = dSf_Match_List.Value(rowz,:);
                    dHr_Sub = dHr_Match_List.Value(rowz,:);
                    dSr_Sub = dSr_Match_List.Value(rowz,:);
                    Tm_Sub  = Tm_Match_List.Value(rowz,:);
                    Tm_Transcendental_Sub  = Tm_Transcendental_Match_List.Value(rowz,:);
                    Nbp_Sub  = Nbp_Match_List.Value(rowz,:);
                    GCFraction_Sub  = GCFraction_Match_List.Value(rowz,:);
                    for x = 1:length(Sx)
                        [P_unique,~,P_ic] = unique(Pn(Sx{x}));
                        P_ic_In_Site_at_Target{w}{w_sub}{x} = P_ic;
                        MolProbesAtEvents{w}{w_sub}{x} = P_unique;
                        MolN_ProbesAtEvents{w}{w_sub}(x) = length(P_unique);
                        Event_Rates_In_Site_at_Target{w}{w_sub}{x}  = Kb_Sub(Sx{x},:);
                        dHeq_In_Site_at_Target{w}{w_sub}{x} = dHeq_Sub(Sx{x},:);
                        dSeq_In_Site_at_Target{w}{w_sub}{x}  = dSeq_Sub(Sx{x},:);
                        dCp_In_Site_at_Target{w}{w_sub}{x}  = dCp_Sub(Sx{x},:);
                        dHf_In_Site_at_Target{w}{w_sub}{x}  = dHf_Sub(Sx{x},:);
                        dSf_In_Site_at_Target{w}{w_sub}{x}  =  dSf_Sub(Sx{x},:);
                        dHr_In_Site_at_Target{w}{w_sub}{x} = dHr_Sub(Sx{x},:);
                        dSr_In_Site_at_Target{w}{w_sub}{x}  = dSr_Sub(Sx{x},:);
                        Tm_In_Site_at_Target{w}{w_sub}{x}  = Tm_Sub(Sx{x},:);
                        Tm_Transcendental_In_Site_at_Target{w}{w_sub}{x}  = Tm_Transcendental_Sub(Sx{x},:);
                        Nbp_In_Site_at_Target{w}{w_sub}{x}  = Nbp_Sub(Sx{x},:);
                        GCFraction_In_Site_at_Target{w}{w_sub}{x}  = GCFraction_Sub(Sx{x},:);
                    end
                    partial_binding_site_map_info_tmp{w}{w_sub} = ...
                        {Sx,...
                        Mol_ProbesAtEventsID{w}{w_sub},...
                        MolProbesAtEvents{w}{w_sub},...
                        P_ic_In_Site_at_Target{w}{w_sub},...
                        Event_Rates_In_Site_at_Target{w}{w_sub},...
                        dHeq_In_Site_at_Target{w}{w_sub},...
                        dSeq_In_Site_at_Target{w}{w_sub},...
                        dHf_In_Site_at_Target{w}{w_sub},...
                        dSf_In_Site_at_Target{w}{w_sub},...
                        dHr_In_Site_at_Target{w}{w_sub},...
                        dSr_In_Site_at_Target{w}{w_sub},...
                        Tm_In_Site_at_Target{w}{w_sub},...
                        Tm_Transcendental_In_Site_at_Target{w}{w_sub},...
                        dCp_In_Site_at_Target{w}{w_sub},...
                        Nbp_In_Site_at_Target{w}{w_sub},...
                        GCFraction_In_Site_at_Target{w}{w_sub}};

                    lo = min(An,Bn);
                    hi = max(An,Bn);
                    [loSorted,ord] = sort(lo);
                    hiSorted = hi(ord);
                    runningMaxHi = cummax(hiSorted);
                    newSite = [true; loSorted(2:end) > runningMaxHi(1:end-1)];
                    StatisticalSiteSorted = uint32(cumsum(newSite));
                    InteractionRegion_ID = zeros(size(StatisticalSiteSorted),'uint32');
                    InteractionRegion_ID(ord) = StatisticalSiteSorted;
                    eventIdx = [Sx{:}];
                    siteLengths = cellfun('length',Sx);
                    %% Site corresponding to each event
                    Row_ID = uint32(rowvec(rowz(eventIdx))); %rowz = [];
                    Ax_ID = uint32(rowvec(An(eventIdx))); %An = [];
                    Bx_ID = uint32(rowvec(Bn(eventIdx))); %Bn = [];
                    IR_ID = uint32(rowvec(InteractionRegion_ID(eventIdx)));
                    Probe_ID = uint32(rowvec(Pn(eventIdx)));%Pn = [];
                    Target_ID = repmat(uint32(u),1,numel(eventIdx));
                    Strand_ID = uint8(rowvec(Sn(eventIdx))); %Sn = [];
                    Site_ID = repelem(uint32(1:numel(Sx)),siteLengths);
                    [Binding_Group_ID,Binding_Probe_ID,Binding_Strand_ID,Binding_Site_ID] = findgroups(Probe_ID(:),Strand_ID(:),Site_ID(:));
                    Binding_Group_ID = uint32(Binding_Group_ID);
                    GroupCoords = [Binding_Probe_ID(:),Binding_Strand_ID(:),Binding_Site_ID(:)];
                    [GroupCoords,groupOrd] = sortrows(GroupCoords,[1 2 3]);
                    sameProbeStrand = GroupCoords(2:end,1) == GroupCoords(1:end-1,1) & GroupCoords(2:end,2) == GroupCoords(1:end-1,2);
                    consecutiveSite = GroupCoords(2:end,3) == GroupCoords(1:end-1,3)+ 1;
                    keepGroup = [true;~(sameProbeStrand & consecutiveSite)];
                    keepGroupOrd = groupOrd(keepGroup);
                    DoesProbeBindSite2_Target_ID = repmat(uint32(w),1,size(keepGroupOrd,1));
                    DoesProbeBindSite2_Probe_ID = uint32(GroupCoords(keepGroup,1));
                    DoesProbeBindSite2_Strand_ID = uint32(GroupCoords(keepGroup,2));
                    DoesProbeBindSite2_Site_ID = uint32(GroupCoords(keepGroup,3));
                    Run_ID_Sorted = uint32(cumsum(keepGroup));
                    BindingGroup_to_Run = zeros(numel(groupOrd),1,'uint32');
                    BindingGroup_to_Run(groupOrd) = Run_ID_Sorted;
                    Binding_Run_ID = BindingGroup_to_Run(double(Binding_Group_ID));
                    Canonical_Site_ID = rowvec(DoesProbeBindSite2_Site_ID(double(Binding_Run_ID)));
                    [~,keep] = unique([double(Binding_Run_ID(:)),double(Row_ID(:))],'rows','stable');
                    Row_ID2 = uint32(Row_ID(keep));
                    Ax_ID2 = uint32(Ax_ID(keep));
                    Bx_ID2 = uint32(Bx_ID(keep));
                    IR_ID2 = uint32(IR_ID(keep));
                    Probe_ID2 = uint32(Probe_ID(keep));
                    Target_ID2 = uint32(Target_ID(keep));
                    Strand_ID2 = uint8(Strand_ID(keep));
                    Site_ID2 = uint32(Canonical_Site_ID(keep));
                    [~,ord2] = sortrows([double(Probe_ID2(:)),double(Strand_ID2(:)),double(Site_ID2(:)),double(Row_ID2(:))],[1 2 3 4]);
                    P2 = Probe_ID2(ord2);
                    St2 = Strand_ID2(ord2);
                    S2 = Site_ID2(ord2);
                    newGroup2 = [true P2(2:end)~=P2(1:end-1) | St2(2:end)~=St2(1:end-1) | S2(2:end)~=S2(1:end-1)]';
                    groupStart2 = find(newGroup2);
                    groupLength2 = diff([groupStart2;numel(Row_ID2)+1]);
                    firstPosition2 = repelem(groupStart2,groupLength2);
                    config2Sorted = uint32((1:numel(Row_ID2))'-firstPosition2+1);
                    Config_ID2 = zeros(numel(Row_ID2),1,'uint32');
                    Config_ID2(ord2) = config2Sorted;
                    [CanonicalSiteKey,TargetList,PreSplitSiteList] = findgroups(Target_ID2(:),Site_ID2(:));
                    Ncanonical = max(CanonicalSiteKey);
                    hasPlus = accumarray(CanonicalSiteKey, Strand_ID2(:)==1,[Ncanonical 1],@any,false);
                    hasMinus = accumarray(CanonicalSiteKey, Strand_ID2(:)==0,[Ncanonical 1],@any,false);
                    CanonicalStatus = uint8(hasPlus) + 2*uint8(hasMinus);
                    isSplit = CanonicalStatus == 3;
                    %% ============================================================
                    % Sort canonical sites by Target -> old Site
                    % ============================================================
                    [~,siteOrd] = sortrows([double(TargetList(:)),double(PreSplitSiteList(:))],[1 2]);
                    Tsite = TargetList(siteOrd);
                    Ssite = PreSplitSiteList(siteOrd);
                    splitSite = isSplit(siteOrd);
                    %% ============================================================
                    % Number of PREVIOUS split sites within each target
                    % ============================================================
                    % First canonical site belonging to each target
                    newTarget = [true; Tsite(2:end) ~= Tsite(1:end-1)];
                    targetStart = find(newTarget);
                    % Global cumulative number of split sites
                    cs = cumsum(double(splitSite));
                    % Number of splits that occurred BEFORE each target starts
                    beforeTarget = zeros(size(targetStart));
                    hasPrevious = targetStart > 1;
                    beforeTarget(hasPrevious) = cs(targetStart(hasPrevious)-1);
                    % Number of canonical sites in each target
                    targetLength = diff([targetStart; numel(Tsite)+1]);
                    % Give every site the cumulative split count that existed
                    % immediately before its target started
                    baseline = reshape(repelem(beforeTarget, targetLength),size(cs));
                    % Number of splits BEFORE the current site, within its target
                    splitBefore = cs - baseline - double(splitSite);
                    %% ============================================================
                    % New first site
                    % ============================================================
                    NewFirstSorted = uint32(double(Ssite) + splitBefore);
                    % Return from Target/Site sorted order to CanonicalSiteKey order
                    NewFirst = zeros(Ncanonical,1,'uint32');
                    NewFirst(siteOrd) = NewFirstSorted;
                    %% ============================================================
                    % Event-level transformed site
                    % ============================================================
                    Site_ID3 = NewFirst(CanonicalSiteKey) + uint32(isSplit(CanonicalSiteKey) & Strand_ID2(:)==1);
                    Site_ID3 = rowvec(Site_ID3);
                    [~,ord3] = sortrows([double(Probe_ID2(:)),double(Target_ID2(:)),double(Strand_ID2(:)),double(Site_ID3(:)),double(Row_ID2(:))],[1 2 3 4 5]);
                    P3  = Probe_ID2(ord3);
                    T3  = Target_ID2(ord3);
                    St3 = Strand_ID2(ord3);
                    S3  = Site_ID3(ord3);
                    newGroup3 = [true P3(2:end)  ~= P3(1:end-1)  | T3(2:end)  ~= T3(1:end-1)  | St3(2:end) ~= St3(1:end-1) | S3(2:end)  ~= S3(1:end-1)]';
                    groupStart3 = find(newGroup3);
                    groupLength3 = diff([groupStart3;numel(Row_ID2)+1]);
                    firstPosition3 = repelem(groupStart3,groupLength3);
                    config3Sorted = uint32((1:numel(Row_ID2))' - firstPosition3 + 1);
                    Config_ID3 = zeros(numel(Row_ID2),1,'uint32');
                    Config_ID3(ord3) = config3Sorted;
                    Old_to_NewPrimary = NewFirst;
                    Old_to_NewPartner = zeros(Ncanonical,1,'uint32');
                    Old_to_NewPartner(isSplit) = NewFirst(isSplit) + 1;
                    %% Old canonical site + strand -> new site
                    % col 1 = strand 0
                    % col 2 = strand 1
                    OldStrand_to_New_HasMinus = zeros(Ncanonical,1,'uint32');
                    OldStrand_to_New_HasPlus = zeros(Ncanonical,1,'uint32');
                    OldStrand_to_New_HasMinus(hasMinus) = NewFirst(hasMinus);
                    OldStrand_to_New_HasPlus(hasPlus) = NewFirst(hasPlus) + uint32(isSplit(hasPlus));
                    %% ============================================================
                    % Build one row for every NEW site
                    % ============================================================
                    % Primary site from every canonical site
                    primaryCanonical = uint32(siteOrd(:));
                    primaryNew = NewFirst(siteOrd);
                    % Additional site generated by split canonical sites
                    splitCanonical = uint32(siteOrd(splitSite));
                    partnerNew = NewFirst(double(splitCanonical)) + 1;
                    New_to_Canonical = [primaryCanonical; splitCanonical];
                    New_Site_ID = [primaryNew; partnerNew];
                    %% Sort transformed sites by Target -> New Site
                    tmpTarget = TargetList(double(New_to_Canonical));
                    [~,q] = sortrows([double(tmpTarget(:)),double(New_Site_ID(:))],[1 2]);
                    New_to_Canonical = New_to_Canonical(q);
                    New_Site_ID       = New_Site_ID(q);
                    %% Reverse mapping
                    c = double(New_to_Canonical);
                    New_to_Target = uint32(TargetList(c));
                    New_to_Old    = uint32(PreSplitSiteList(c));
                    %% ============================================================
                    % Strand represented by each NEW site
                    % ============================================================
                    % If canonical site has strand 0, primary is strand 0.
                    % Otherwise primary is strand 1.
                    New_Strand = uint8(~hasMinus(c));
                    % Second site of a split canonical site is always strand 1
                    isPartnerRow = New_Site_ID ~= NewFirst(c);
                    New_Strand(isPartnerRow) = 1;
                    %% ============================================================
                    % Partner in NEW target-local site coordinates
                    % ============================================================
                    Pair_New = zeros(size(New_Site_ID),'uint32');
                    splitRow = isSplit(c);
                    idx0 = splitRow & New_Strand==0;
                    idx1 = splitRow & New_Strand==1;
                    Pair_New(idx0) = New_Site_ID(idx0) + 1;
                    Pair_New(idx1) = New_Site_ID(idx1) - 1;
                    outVars = {...
                        Binding_Group_ID Binding_Run_ID DoesProbeBindSite2_Probe_ID DoesProbeBindSite2_Target_ID DoesProbeBindSite2_Strand_ID DoesProbeBindSite2_Site_ID ...
                        Row_ID2 Ax_ID2 Bx_ID2 IR_ID2 Strand_ID2 Probe_ID2 Target_ID2 Site_ID2 Config_ID2 ...
                        Config_ID3 Site_ID3 New_to_Target New_Site_ID PreSplitSiteList TargetList New_to_Old  New_Strand Pair_New Old_to_NewPrimary Old_to_NewPartner OldStrand_to_New_HasMinus OldStrand_to_New_HasPlus}';
                    for vv = 1:length(outName)
                        out(w_sub).(outName{vv}) = rowvec(outVars{vv});
                    end
                end
            end
            parsave_partial_binding_site_map_info([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(batch_nums_to_check(w)) '.mat'],partial_binding_site_map_info_tmp{w})
            P_ic_In_Site_at_Target{w}=[];
            MolProbesAtEvents{w}=[];
            MolN_ProbesAtEvents{w}=[];
            Event_Rates_In_Site_at_Target{w}=[];
            dHeq_In_Site_at_Target{w}=[];
            dSeq_In_Site_at_Target{w}=[];
            dHf_In_Site_at_Target{w}=[];
            dSf_In_Site_at_Target{w}=[];
            dHr_In_Site_at_Target{w}=[];
            dSr_In_Site_at_Target{w}=[];
            Tm_In_Site_at_Target{w}=[];
            Tm_Transcendental_In_Site_at_Target{w}=[];
            dCp_In_Site_at_Target{w}=[];
            Nbp_In_Site_at_Target{w}=[];
            GCFraction_In_Site_at_Target{w}=[];
            outv = struct();
            for vv = 1:length(outName)
                outv.(outName{vv}) = horzcat(out(:).(outName{vv}));
            end
            fname = fullfile(gene_hit_mapping_FileDataStoreFolder,sprintf(strcat('(',TranscriptName,')',designerName,'_coordinate_mapping_info_batch_%04d.mat'), batch_nums_to_check(w)));
            parsave_partial_binding_site_map_info(fname,outv);
            progress(wb);
        end
        wb.delete();
        fprintf('\n')
        fprintf('\n')
    end

    fprintf("Finding Largest Number of Target Binding Sites Across All Batches")
    fprintf('\n')
    fprintf('\n')
    clear gene_names
    clear P_ic_In_Site_at_Target MolProbesAtEvents MolN_ProbesAtEvents Event_Rates_In_Site_at_Target
    clear dHeq_In_Site_at_Target dSeq_In_Site_at_Target dHf_In_Site_at_Target dSf_In_Site_at_Target dHr_In_Site_at_Target
    clear dSr_In_Site_at_Target Tm_In_Site_at_Target dCp_In_Site_at_Target GCFraction_In_Site_at_Target Nbp_In_Site_at_Target
    MaxSitesInBatch = zeros(1,N_siteMappingBatches);
    wb = parwaitbar(N_siteMappingBatches,'WaitMessage','Checking');
    parfor w = 1:N_siteMappingBatches
        if isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat'])
            % partial_binding_site_map_info_tmp = load([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat']).partial_binding_site_map_info_tmp;
            % MaxSitesInBatch(w) = max(cell2mat(cellfun(@(x) length(x{1}),partial_binding_site_map_info_tmp,'Un',0)));
            tmp_file = matfile([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat']);
            MaxSitesInBatch(w) = max(cell2mat(cellfun(@(x) length(x{1}),tmp_file.partial_binding_site_map_info_tmp,'Un',0)));
        end
        progress(wb);
    end
    wb.delete();
    fprintf('\n')
    fprintf('\n')
    fprintf("Aggregating probe target binding site map batches")
    fprintf('\n')
    fprintf('\n')
    Num_of_Molecule_Sites = struct('Num_of_Molecule_Sites', cell(1, N_siteMappingBatches));
    Mol_ProbesAtEventsID = struct('Mol_ProbesAtEventsID',cell(1,N_siteMappingBatches));
    MolProbesAtEvents = struct('MolProbesAtEvents',cell(1,N_siteMappingBatches));
    MolN_ProbesAtEvents = struct('MolN_ProbesAtEvents',cell(1,N_siteMappingBatches));
    PTS_DPS_unique_vector = struct('PTS_DPS_unique_vector',cell(1,N_siteMappingBatches));
    PTSM_DPS_eq_unique_vector = struct('PTSM_DPS_eq_unique_vector',cell(1,N_siteMappingBatches));
    PTSM_DPS_fr_unique_vector = struct('PTSM_DPS_fr_unique_vector',cell(1,N_siteMappingBatches));
    PTSM_DPS_Tm_unique_vector = struct('PTSM_DPS_Tm_unique_vector',cell(1,N_siteMappingBatches));
    Kb_mod_vector =struct('Kb_mod_vector',cell(1,N_siteMappingBatches));
    dHeq_mod_vector = struct('dHeq_mod_vector',cell(1,N_siteMappingBatches));
    dSeq_mod_vector = struct('dSeq_mod_vector',cell(1,N_siteMappingBatches));
    dHf_mod_vector = struct('dHf_mod_vector',cell(1,N_siteMappingBatches));
    dSf_mod_vector = struct('dSf_mod_vector',cell(1,N_siteMappingBatches));
    dHr_mod_vector = struct('dHr_mod_vector',cell(1,N_siteMappingBatches));
    dSr_mod_vector =struct('dSr_mod_vector',cell(1,N_siteMappingBatches));
    Tm_mod_vector = struct('Tm_mod_vector',cell(1,N_siteMappingBatches));
    Tm_Transcendental_mod_vector = struct('Tm_Transcendental_mod_vector',cell(1,N_siteMappingBatches));
    dCp_mod_vector = struct('dCp_mod_vector',cell(1,N_siteMappingBatches));
    Nbp_mod_vector = struct('Nbp_mod_vector',cell(1,N_siteMappingBatches));
    GCFraction_mod_vector = struct('GCFraction_mod_vector',cell(1,N_siteMappingBatches));
    wb = parwaitbar(N_siteMappingBatches+17,'WaitMessage','Aggregating');
    parfor w = 1:N_siteMappingBatches
        pause(0.1);
        if isfile([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat'])
            if (load_files)
                partial_binding_site_map_info_tmp = load([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat']).partial_binding_site_map_info_tmp;
                PTS_DPS_unique_vector(w).PTS_DPS_unique_vector = CATnWrapper(arrayfun(@(w_sub) [cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}', 'Un', 0))   ...
                    Batch_siteMapping_Constant.Value{w}(w_sub)*ones(length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}', 'UniformOutput', 0))),1) ...
                    cell2mat(arrayfun(@(x) x*ones(1,length(partial_binding_site_map_info_tmp{w_sub}{3}{x})),1:length(partial_binding_site_map_info_tmp{w_sub}{1}),'Un',0))' ],...
                    1:length(partial_binding_site_map_info_tmp),'Un',0),1);
                PTSM_DPS_eq_unique_vector(w).PTSM_DPS_eq_unique_vector = CATnWrapper(arrayfun(@(w_sub) ...
                    [repelem(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0)),N_methods,1) ...
                    Batch_siteMapping_Constant.Value{w}(w_sub)*repelem(ones(length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'UniformOutput', 0))),1),N_methods,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(partial_binding_site_map_info_tmp{w_sub}{3}{x})),1:length(partial_binding_site_map_info_tmp{w_sub}{1}),'Un',0))',N_methods,1) ....
                    repmat([1:N_methods]',[length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0))) 1])],...
                    1:length(partial_binding_site_map_info_tmp),'Un',0),1);
                PTSM_DPS_fr_unique_vector(w).PTSM_DPS_fr_unique_vector = CATnWrapper(arrayfun(@(w_sub) ...
                    [repelem(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0)),N_methods2,1) ...
                    Batch_siteMapping_Constant.Value{w}(w_sub)*repelem(ones(length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'UniformOutput', 0))),1),N_methods2,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(partial_binding_site_map_info_tmp{w_sub}{3}{x})),1:length(partial_binding_site_map_info_tmp{w_sub}{1}),'Un',0))',N_methods2,1) ....
                    repmat([1:N_methods2]',[length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0))) 1])],...
                    1:length(partial_binding_site_map_info_tmp),'Un',0),1);
                PTSM_DPS_Tm_unique_vector(w).PTSM_DPS_Tm_unique_vector = CATnWrapper(arrayfun(@(w_sub) ...
                    [repelem(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0)),N_methods3,1) ...
                    Batch_siteMapping_Constant.Value{w}(w_sub)*repelem(ones(length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'UniformOutput', 0))),1),N_methods3,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(partial_binding_site_map_info_tmp{w_sub}{3}{x})),1:length(partial_binding_site_map_info_tmp{w_sub}{1}),'Un',0))',N_methods3,1) ....
                    repmat([1:N_methods3]',[length(cell2mat(cellfun(@(x) x, partial_binding_site_map_info_tmp{w_sub}{3}(:), 'Un', 0))) 1])],...
                    1:length(partial_binding_site_map_info_tmp),'Un',0),1);
                Num_of_Molecule_Sites(w).Num_of_Molecule_Sites = cellfun(@(x) length(x{1}),partial_binding_site_map_info_tmp);
                Mol_ProbesAtEventsID(w).Mol_ProbesAtEventsID = cellfun(@(x) x{2},partial_binding_site_map_info_tmp,'Un',0);
                MolProbesAtEvents(w).MolProbesAtEvents = cellfun(@(x) x{3},partial_binding_site_map_info_tmp,'Un',0);
                MolN_ProbesAtEvents(w).MolN_ProbesAtEvents = cellfun(@(x) cellfun(@length,x{3}),partial_binding_site_map_info_tmp,'Un',0);
                Kb_mod_vector(w).Kb_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) sum(y{5}{x}(y{4}{x}==p,:),1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dHeq_mod_vector(w).dHeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{6}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dSeq_mod_vector(w).dSeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{7}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dHf_mod_vector(w).dHf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{8}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dSf_mod_vector(w).dSf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{9}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dHr_mod_vector(w).dHr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{10}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dSr_mod_vector(w).dSr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{11}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                Tm_mod_vector(w).Tm_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{12}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                Tm_Transcendental_mod_vector(w).Tm_Transcendental_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{13}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                dCp_mod_vector(w).dCp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{14}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                Nbp_mod_vector(w).Nbp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{15}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                GCFraction_mod_vector(w).GCFraction_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{16}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % Kb_mod_vector(w).Kb_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) sum(y{5}{x}(y{4}{x}==p,:),1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dHeq_mod_vector(w).dHeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{6}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dSeq_mod_vector(w).dSeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{7}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dHf_mod_vector(w).dHf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{8}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dSf_mod_vector(w).dSf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{9}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dHr_mod_vector(w).dHr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{10}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dSr_mod_vector(w).dSr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{11}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % Tm_mod_vector(w).Tm_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{12}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % Tm_Transcendental_mod_vector(w).Tm_Transcendental_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{13}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % dCp_mod_vector(w).dCp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{14}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % Nbp_mod_vector(w).Nbp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{15}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
                % GCFraction_mod_vector(w).GCFraction_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{16}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),partial_binding_site_map_info_tmp,'Un',0))';
            else
                tmp_file = matfile([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(w) '.mat']);
                PTS_DPS_unique_vector(w).PTS_DPS_unique_vector = CATnWrapper(cellfun(@(individual_target_binding_site_map_info_tmp,w_sub)...
                    [cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0))   ...
                    w_sub*ones(length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'UniformOutput', 0))),1) ...
                    cell2mat(arrayfun(@(x) x*ones(1,length(individual_target_binding_site_map_info_tmp{3}{x})),1:length(individual_target_binding_site_map_info_tmp{1}),'Un',0))' ],...
                    tmp_file.partial_binding_site_map_info_tmp,num2cell(Batch_siteMapping_Constant.Value{w}),'Un',0),1);
                PTSM_DPS_eq_unique_vector(w).PTSM_DPS_eq_unique_vector = CATnWrapper(cellfun(@(individual_target_binding_site_map_info_tmp,w_sub)...
                    [repelem(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0)),N_methods,1) ...(tmp_file.partial_binding_site_map_info_tmp)
                    w_sub*repelem(ones(length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'UniformOutput', 0))),1),N_methods,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(individual_target_binding_site_map_info_tmp{3}{x})),1:length(individual_target_binding_site_map_info_tmp{1}),'Un',0))',N_methods,1) ....
                    repmat([1:N_methods]',[length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0))) 1])],...
                    tmp_file.partial_binding_site_map_info_tmp,num2cell(Batch_siteMapping_Constant.Value{w}),'Un',0),1);
                PTSM_DPS_fr_unique_vector(w).PTSM_DPS_fr_unique_vector = CATnWrapper(cellfun(@(individual_target_binding_site_map_info_tmp,w_sub)...
                    [repelem(cell2mat(cellfun(@(x) x,individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0)),N_methods2,1) ...
                    w_sub*repelem(ones(length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'UniformOutput', 0))),1),N_methods2,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(individual_target_binding_site_map_info_tmp{3}{x})),1:length(individual_target_binding_site_map_info_tmp{1}),'Un',0))',N_methods2,1) ....
                    repmat([1:N_methods2]',[length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0))) 1])],...
                    tmp_file.partial_binding_site_map_info_tmp,num2cell(Batch_siteMapping_Constant.Value{w}),'Un',0),1);
                PTSM_DPS_Tm_unique_vector(w).PTSM_DPS_Tm_unique_vector = CATnWrapper(cellfun(@(individual_target_binding_site_map_info_tmp,w_sub)...
                    [repelem(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0)),N_methods3,1) ...
                    w_sub*repelem(ones(length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'UniformOutput', 0))),1),N_methods3,1) ...
                    repelem(cell2mat(arrayfun(@(x) x*ones(1,length(individual_target_binding_site_map_info_tmp{3}{x})),1:length(individual_target_binding_site_map_info_tmp{1}),'Un',0))',N_methods3,1) ....
                    repmat([1:N_methods3]',[length(cell2mat(cellfun(@(x) x, individual_target_binding_site_map_info_tmp{3}(:), 'Un', 0))) 1])],...
                    tmp_file.partial_binding_site_map_info_tmp,num2cell(Batch_siteMapping_Constant.Value{w}),'Un',0),1);
                Num_of_Molecule_Sites(w).Num_of_Molecule_Sites = cellfun(@(x) length(x{1}),tmp_file.partial_binding_site_map_info_tmp);
                Mol_ProbesAtEventsID(w).Mol_ProbesAtEventsID = cellfun(@(x) x{2},tmp_file.partial_binding_site_map_info_tmp,'Un',0);
                MolProbesAtEvents(w).MolProbesAtEvents = cellfun(@(x) x{3},tmp_file.partial_binding_site_map_info_tmp,'Un',0);
                MolN_ProbesAtEvents(w).MolN_ProbesAtEvents = cellfun(@(x) cellfun(@length,x{3}),tmp_file.partial_binding_site_map_info_tmp,'Un',0);
                Kb_mod_vector(w).Kb_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) sum(y{5}{x}(y{4}{x}==p,:),1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dHeq_mod_vector(w).dHeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{6}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dSeq_mod_vector(w).dSeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{7}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dHf_mod_vector(w).dHf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{8}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dSf_mod_vector(w).dSf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{9}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dHr_mod_vector(w).dHr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{10}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dSr_mod_vector(w).dSr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{11}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                Tm_mod_vector(w).Tm_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{12}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                Tm_Transcendental_mod_vector(w).Tm_Transcendental_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{13}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                dCp_mod_vector(w).dCp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{14}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                Nbp_mod_vector(w).Nbp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{15}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                GCFraction_mod_vector(w).GCFraction_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{16}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dHeq_mod_vector(w).dHeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{6}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dSeq_mod_vector(w).dSeq_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{7}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dHf_mod_vector(w).dHf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{8}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dSf_mod_vector(w).dSf_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{9}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dHr_mod_vector(w).dHr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{10}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dSr_mod_vector(w).dSr_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{11}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % Tm_mod_vector(w).Tm_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{12}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % Tm_Transcendental_mod_vector(w).Tm_Transcendental_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{13}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % dCp_mod_vector(w).dCp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{14}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % Nbp_mod_vector(w).Nbp_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{15}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
                % GCFraction_mod_vector(w).GCFraction_mod_vector = cell2mat(cellfun(@(y) cell2mat(arrayfun(@(x) cell2mat(arrayfun(@(p) min(y{16}{x}(y{4}{x}==p,:),[],1),1:length(y{3}{x}),'Un',0)), 1:length(y{1}),'Un',0)),tmp_file.partial_binding_site_map_info_tmp,'Un',0))';
            end
        end
        progress(wb);
    end
    PTS_DPS_unique_vector = vertcat(PTS_DPS_unique_vector(:).PTS_DPS_unique_vector);
    PTSM_DPS_eq_unique_vector = vertcat(PTSM_DPS_eq_unique_vector(:).PTSM_DPS_eq_unique_vector);
    PTSM_DPS_fr_unique_vector = vertcat(PTSM_DPS_fr_unique_vector(:).PTSM_DPS_fr_unique_vector);
    PTSM_DPS_Tm_unique_vector = vertcat(PTSM_DPS_Tm_unique_vector(:).PTSM_DPS_Tm_unique_vector);
    Kb_mod_vector = vertcat(Kb_mod_vector(:).Kb_mod_vector);
    dHeq_mod_vector =vertcat(dHeq_mod_vector(:).dHeq_mod_vector);
    dSeq_mod_vector = vertcat(dSeq_mod_vector(:).dSeq_mod_vector);
    dHf_mod_vector = vertcat(dHf_mod_vector(:).dHf_mod_vector);
    dSf_mod_vector = vertcat(dSf_mod_vector(:).dSf_mod_vector);
    dHr_mod_vector = vertcat(dHr_mod_vector(:).dHr_mod_vector);
    dSr_mod_vector = vertcat(dSr_mod_vector(:).dSr_mod_vector);
    dCp_mod_vector = vertcat(dCp_mod_vector(:).dCp_mod_vector);
    Tm_mod_vector = vertcat(Tm_mod_vector(:).Tm_mod_vector);
    Tm_Transcendental_mod_vector = vertcat(Tm_Transcendental_mod_vector(:).Tm_Transcendental_mod_vector);
    Nbp_mod_vector = vertcat(Nbp_mod_vector(:).Nbp_mod_vector);
    GCFraction_mod_vector = vertcat(GCFraction_mod_vector(:).GCFraction_mod_vector);
    % dGeq_mod_vector = dHeq_mod_vector - (T_hybrid+273.15)*dSeq_mod_vector;
    % dGf_mod_vector = dHf_mod_vector - (T_hybrid+273.15)*dSf_mod_vector;
    % dGr_mod_vector = dHr_mod_vector - (T_hybrid+273.15)*dSr_mod_vector;
    % Keq_mod_vector = exp(-dGeq_mod_vector/(kb*(T_hybrid+273.15)));
    % Kf_mod_vector = exp(-dGf_mod_vector/(kb*(T_hybrid+273.15)));
    % Kr_mod_vector = exp(-dGr_mod_vector/(kb*(T_hybrid+273.15)));
    Num_of_Molecule_Sites = horzcat(Num_of_Molecule_Sites(:).Num_of_Molecule_Sites);progress(wb);
    Mol_ProbesAtEventsID = horzcat(Mol_ProbesAtEventsID(:).Mol_ProbesAtEventsID);progress(wb);
    MolProbesAtEvents = horzcat(MolProbesAtEvents(:).MolProbesAtEvents);progress(wb);
    MolN_ProbesAtEvents = horzcat(MolN_ProbesAtEvents(:).MolN_ProbesAtEvents);progress(wb);
    DoesProbeBindSite = ndSparse.build(PTS_DPS_unique_vector,ones(size(PTS_DPS_unique_vector,1),1),[size(probes,1) numNames max(MaxSitesInBatch)]);progress(wb);
    Nbp_mod = ndSparse.build(PTS_DPS_unique_vector,Nbp_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch)]);progress(wb);clear dNbp_mod_vector
    GCFraction_mod = ndSparse.build(PTS_DPS_unique_vector,GCFraction_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch)]);progress(wb);clear GCFraction_mod_vector PTS_DPS_unique_vector
    dHf_mod = ndSparse.build(PTSM_DPS_fr_unique_vector,dHf_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods2]);progress(wb);clear dHf_mod_vector
    dSf_mod = ndSparse.build(PTSM_DPS_fr_unique_vector,dSf_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods2]);progress(wb);clear dSf_mod_vector
    dHr_mod = ndSparse.build(PTSM_DPS_fr_unique_vector,dHr_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods2]);progress(wb);clear dHr_mod_vector
    dSr_mod = ndSparse.build(PTSM_DPS_fr_unique_vector,dSr_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods2]);progress(wb);clear dSr_mod_vector PTSM_DPS_fr_unique_vector
    Tm_mod = ndSparse.build(PTSM_DPS_Tm_unique_vector,Tm_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods3]);progress(wb);clear Tm_mod_vector PTSM_DPS_Tm_unique_vector
    Tm_Transcendental_mod = ndSparse.build(PTSM_DPS_eq_unique_vector,Tm_Transcendental_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods3]);progress(wb);clear Tm_Transcendental_mod_vector    
    Kb_mod = ndSparse.build(PTSM_DPS_eq_unique_vector,Kb_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods]);progress(wb);clear Kb_mod_vector
    dHeq_mod = ndSparse.build(PTSM_DPS_eq_unique_vector,dHeq_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods]);progress(wb);clear dHeq_mod_vector
    dSeq_mod = ndSparse.build(PTSM_DPS_eq_unique_vector,dSeq_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods]);progress(wb);clear dSeq_mod_vector
    dCp_mod = ndSparse.build(PTSM_DPS_eq_unique_vector,dCp_mod_vector,[size(probes,1) numNames max(MaxSitesInBatch) N_methods]);progress(wb);clear dCp_mod_vector PTSM_DPS_eq_unique_vector
    wb.delete();
    fprintf('\n')
    fprintf('\n')
    %MolN_SitesBoundaryMax{u} = InInterval_Cmax(nonSubset);
    %MolN_SitesBoundaryMin{u} = InInterval_Cmin(nonSubset);
    %Num_of_Molecule_Sites(u) = length(Sx);
    % one directory (Pi,Ti).
    % 1 probe binds proposed site
    % 2+ probes bind proposed site
    %find(x,u,:) == 1. fixed u, changing x.
    % sites Cmin and Cmax.; type filter set some to zero.
    %finding first one then second.
    %overlap of Cmin and Cmax
    %  (P's, Specific Target, S's)
    %needs to be careful and not losen restrictions on sites that cannot
    %both be bound (if probes at distant regions used in the same probe set
    %appear close to each other on off-target within site mapping)/
    %An = [1 2 4 6].'; Bn = [3 5 7 9].';  12 23 34
    %An = [1 2 3 5 6 9 11 13].'; Bn = [3 4 7 8 12 10 14 15].'; 123 345 56 57 78
    %An = [1 2 3 5 6 9 11 13].'; Bn = [3 4 7 8 10 12 14 15].';  123 345 56 67 78
    %An = [1 2 4 5 7 9 12 15].'; Bn = [3 6 8 11 10 13 14 16].'; 12 234 345 456 67 8
    %An = [1 3 5 6 9].'; Bn = [2 4 6 8 10].'; 1 2 34 5
    %An = [1 3 5 7 9].'; Bn = [2 4 6 8 10].'; 1 2 3 4 5
    %An = [1 2 5 8].'; Bn = [3 9 6 10].'; 12 23 24
    %An = [1 6 12 17 22 34 41 51].'; Bn = [9 14 20 25 30 40 49 60].'; 12 23 34 45 6 7 8
    %An = [1 2 3 4 5 6 8 11 15 17].'; Bn = [7 9 10 12 13 14 16 17 18 19].';%123456 234567 45678 789 8910
    %An = [1 2 3 4 5 6 8 12 15 17].'; Bn = [7 9 10 11 13 14 16 17 18 19].';%123456 234567 5678 789 8910
    %Cmin  Cmax
    %for proposed p at target j
    %find all sites bind,  ordered.
    %if only one probe binds site (filter to get unique)
    %but if multiple probes bind site then grouped ordering of sites
    %turning to zero.
    %P_S
    fprintf("Filtering Binding Site Map to be non-overlapping in adjacent binding site regions between probes on individual targets.")
    fprintf('\n')
    fprintf('\n')
    DoesProbeBindSite2 = DoesProbeBindSite;
    wb = parwaitbar(size(probes,1),'WaitMessage', 'Filtering');
    for p=1:size(probes,1)
        for i=find(sum(DoesProbeBindSite2(p,:,:),3)>0)%molecules where probe hits
            Iz = find(diff([0 full(reshape(DoesProbeBindSite2(p,i,:),[1 size(DoesProbeBindSite2,3)])) 0])>0);
            if (~isempty(Iz))
                DoesProbeBindSite2(p,i,setdiff(1:size(DoesProbeBindSite2,3),Iz)) = 0;
            end
        end
        progress(wb);
    end
    wb.delete();
    save([settings.FolderRootName filesep '(' TranscriptName ')_binding_hits_map' settings.designerName '.mat'],'DoesProbeBindSite','DoesProbeBindSite2','MolN_ProbesAtEvents','Num_of_Molecule_Sites','Mol_ProbesAtEventsID','MolProbesAtEvents','-v7.3')
    save([settings.FolderRootName filesep '(' TranscriptName  ')_Tm' num2str(T_hybrid) '_BindingEnergyMatrix' settings.designerName '.mat'],'Kb_mod','-v7.3')
    save([settings.FolderRootName filesep '(' TranscriptName ')_BindingMatrices' settings.designerName '.mat'],'dHeq_mod','dSeq_mod','dHf_mod','dSf_mod','dHr_mod','dSr_mod','Tm_mod','Tm_Transcendental_mod','dCp_mod','-v7.3')
    save([settings.FolderRootName filesep '(' TranscriptName ')_BasePairMatrices' settings.designerName '.mat'],'Nbp_mod','GCFraction_mod','-v7.3')
    fprintf('\n')
    fprintf('\n')
    fprintf("Deleting temporary probe-target batch binding site map files")
    fprintf('\n')
    fprintf('\n')
    wb = parwaitbar(N_siteMappingBatches,'WaitMessage', 'Deleting');
    parfor i = 1:N_siteMappingBatches
        if exist([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(i) '.mat'],'file')        %delete temp mat file if already exists
            delete([FolderRootName filesep '(' TranscriptName ')' designerName '_BindingSiteMapInfo_batch' num2str(i) '.mat'])
        end
        progress(wb);
    end
    wb.delete();
    fprintf('\n')
    fprintf('\n')

    coordinate_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_coordinate_info' settings.designerName '.mat']);
    coordinate_struct_Mat = fullfile(settings.FolderRootName,['(' TranscriptName ')_' settings.rootName '_coordinate_info_struct' settings.designerName '.mat']);
    iscoordinateInfoValidA = false;
    iscoordinateInfoValidB = false;
    if (isfile(coordinate_Mat))
        d = dir(coordinate_Mat);
        if (d.bytes>0)
            iscoordinateInfoValidA = true;
        end
    end
    if (isfile(coordinate_struct_Mat))
        d = dir(coordinate_struct_Mat);
        if (d.bytes>0)
            iscoordinateInfoValidB = true;
        end
    end

    iscoordinateInfoValid = (iscoordinateInfoValidA&iscoordinateInfoValidB==true);
    if (~iscoordinateInfoValid)
        dsCoordinateInfo = fileDatastore(fullfile(gene_hit_mapping_FileDataStoreFolder,sprintf(strcat('(',TranscriptName,')',designerName,'_coordinate_mapping_info_batch_*.mat'))),'ReadFcn', @(x) load(x).partial_binding_site_map_info_tmp,'FileExtensions','.mat');
        dsCoordinateInfo.Files = sort(dsCoordinateInfo.Files);
        CoordinateStruct = [];
        while hasdata(dsCoordinateInfo)
            tmp = read(dsCoordinateInfo);
            if ~isempty(CoordinateStruct)
                for vv = 1:length(outName)
                    tmp1 = {CoordinateStruct.(outName{vv}) tmp.(outName{vv})};
                    CoordinateStruct.(outName{vv}) = horzcat(tmp1{:}); clear tmp1
                end
            else
                CoordinateStruct = tmp;
            end
        end
        NTarget = double(max(CoordinateStruct.New_to_Target));
        NSite3  = double(max(CoordinateStruct.New_Site_ID));
        NOldMax = double(max(CoordinateStruct.PreSplitSiteList));
        idxNew = sub2ind([NTarget NSite3], double(CoordinateStruct.New_to_Target(:)), double(CoordinateStruct.New_Site_ID(:)));
        %% New -> old physical site
        CoordinateStruct.NewToOld_TS = zeros(NTarget,NSite3,'uint32');
        CoordinateStruct.NewToOld_TS(idxNew) = CoordinateStruct.New_to_Old;
        %% Strand encoded by transformed site
        CoordinateStruct.NewStrand_TS = zeros(NTarget,NSite3,'uint8');
        CoordinateStruct.NewStrand_TS(idxNew) = CoordinateStruct.New_Strand;
        %% Structural opposite site
        % 0 means there is no physical opposite-strand site.
        CoordinateStruct.Pair_TS = zeros(NTarget,NSite3,'uint32');
        CoordinateStruct.Pair_TS(idxNew) = CoordinateStruct.Pair_New;
        %% Which matrix positions are actual transformed sites?
        CoordinateStruct.SiteExists_TS = false(NTarget,NSite3);
        CoordinateStruct.SiteExists_TS(idxNew) = true;
        %% Which actual sites have an opposite strand?
        CoordinateStruct.HasPair_TS = CoordinateStruct.Pair_TS ~= 0;
        CoordinateStruct.PairSafe_TS = CoordinateStruct.Pair_TS;
        [~,Sgrid] = ndgrid(uint32(1:NTarget), uint32(1:NSite3));
        unpaired = CoordinateStruct.SiteExists_TS & ~CoordinateStruct.HasPair_TS;
        CoordinateStruct.PairSafe_TS(unpaired) = Sgrid(unpaired);
        CoordinateStruct.CanonicalKey_TS = zeros(NTarget,NOldMax,'uint32');
        idxCanonical = sub2ind([NTarget NOldMax], double(CoordinateStruct.TargetList), double(CoordinateStruct.PreSplitSiteList));
        [CanonicalSiteKey,~,~] = findgroups(CoordinateStruct.Target_ID2(:),CoordinateStruct.Site_ID2(:));
        Ncanonical = max(CanonicalSiteKey);
        CoordinateStruct.CanonicalKey_TS(idxCanonical) = uint32(1:Ncanonical);  
    save(coordinate_Mat,'-mat','CoordinateStruct','-v7.3');
    save(coordinate_struct_Mat,'-mat','-struct','CoordinateStruct','-v7.3');
    else

    end
    % try
    %    modSaveMap = {
    %     'BindingMatrices',{
    %     'dHf_mod', 'MR','_dHInfo','dHf_Match', 'Min'
    %     'dHr_mod', 'MR','_dHInfo', 'dHr_Match', 'Min'
    %     'dHeq_mod', 'MR','_dHInfo', 'dHeq_Match', 'Min'
    %     'dSf_mod','MR', '_dSInfo', 'dSf_Match', 'Min'
    %     'dSr_mod','MR', '_dSInfo', 'dSr_Match', 'Min'
    %     'dSeq_mod','MR', '_dSInfo', 'dSeq_Match', 'Min'
    %     'dCp_mod','MR','_dCpInfo', 'dCpeq_Match', 'Min'
    %     'dCpf_mod','MR','_dCpInfo', 'dCpf_Match', 'Min'
    %     'dCpr_mod','MR','_dCpInfo', 'dCpr_Match', 'Min'
    %     'Tm_mod','MR','_TmInfo', 'Tm_Match', 'Min'
    %     'TranscendentalTm_mod','MR','_TranscendentalTmInfo', 'TranscendentalTm_MatchWith_Cp', 'Min'
    %     }
    %     strcat('Tm', num2str(T_hybrid), '_BindingEnergyMatrix'),{
    %     'Kb_mod','MR', '_dKbInfo', 'Kb_Match','Sum'
    %     }
    %     'BasePairMatrices',{
    %     'Nbp_mod','MR', '_BasePairInfo', 'Nbp_Match', 'Max'
    %     'GCFraction_mod','MR', '_BasePairInfo', 'GCFraction_Match', 'Min'
    %     'IsComplement_mod','MR', '_BasePairInfo', 'IsComplement_Match', 'Min'
    %     'IsSelfComplement_mod','MR', '_BasePairInfo', 'IsSelfComplement_Match', 'Min'
    %     }
    %     'BindingMatrices_Uncertainty',{
    %     'dHfSR_mod','MR','_Uncertainty_dHInfo', 'dHf_MatchSR', 'Min'
    %     'dHfVar_mod','MR', '_Uncertainty_dHInfo','dHf_MatchVar', 'Min'
    %     'dHfVarWithCov_mod','MR','_Uncertainty_dHInfo', 'dHf_MatchVarWithCov', 'Min'
    %     'dHrSR_mod','MR','_Uncertainty_dHInfo', 'dHr_MatchSR', 'Min'
    %     'dHrVar_mod','MR','_Uncertainty_dHInfo', 'dHr_MatchVar', 'Min'
    %     'dHrVarWithCov_mod','MR','_Uncertainty_dHInfo', 'dHr_MatchVarWithCov', 'Min'
    %     'dHeqSR_mod','MR','_Uncertainty_dHInfo', 'dHeq_MatchSR', 'Min'
    %     'dHeqVar_mod','MR','_Uncertainty_dHInfo', 'dHeq_MatchVar', 'Min'
    %     'dHeqVarWithCov_mod','MR','_Uncertainty_dHInfo', 'dHeq_MatchVarWithCov', 'Min'
    %     'dSfSR_mod','MR','_Uncertainty_dSInfo', 'dSf_MatchSR', 'Min'
    %     'dSfVar_mod','MR', '_Uncertainty_dSInfo', 'dSf_MatchVar', 'Min'
    %     'dSfVarWithCov_mod','MR', '_Uncertainty_dSInfo', 'dSf_MatchVarWithCov', 'Min'
    %     'dSrSR_mod','MR', '_Uncertainty_dSInfo', 'dSr_MatchSR', 'Min'
    %     'dSrVar_mod','MR', '_Uncertainty_dSInfo', 'dSr_MatchVar', 'Min'
    %     'dSrVarWithCov_mod','MR','_Uncertainty_dSInfo', 'dSr_MatchVarWithCov', 'Min'
    %     'dSeqSR_mod','MR','_Uncertainty_dSInfo', 'dSeq_MatchSR', 'Min'
    %     'dSeqVar_mod','MR','_Uncertainty_dSInfo', 'dSeq_MatchVar', 'Min'
    %     'dSeqVarWithCov_mod','MR','_Uncertainty_dSInfo', 'dSeq_MatchVarWithCov', 'Min'
    %     'dCpfSR_mod','MR','_Uncertainty_dCpInfo', 'dCpf_MatchSR', 'Min'
    %     'dCpfVar_mod','MR', '_Uncertainty_dCpInfo','dCpf_MatchVar', 'Min'
    %     'dCpfVarWithCov_mod','MR','_Uncertainty_dCpInfo', 'dCpf_MatchVarWithCov', 'Min'
    %     'dCprSR_mod','MR', '_Uncertainty_dCpInfo','dCpr_MatchSR', 'Min'
    %     'dCprVar_mod','MR', '_Uncertainty_dCpInfo','dCpr_MatchVar', 'Min'
    %     'dCprVarWithCov_mod','MR','_Uncertainty_dCpInfo', 'dCpr_MatchVarWithCov', 'Min'
    %     'dCpSR_mod','MR', '_Uncertainty_dCpInfo','dCpeq_MatchSR', 'Min'
    %     'dCpVar_mod','MR','_Uncertainty_dCpInfo', 'dCpeq_MatchVar', 'Min'
    %     'dCpVarWithCov_mod','MR','_Uncertainty_dCpInfo', 'dCpeq_MatchVarWithCov', 'Min'
    %     }
    %     'BindingConfigurationMatrices',{
    %     'dHf_modConfiguration', 'MC','_dHInfo','dHf_Match', 'None'
    %     'dHr_modConfiguration', 'MC','_dHInfo', 'dHr_Match', 'None'
    %     'dHeq_modConfiguration', 'MC','_dHInfo', 'dHeq_Match', 'None'
    %     'dSf_modConfiguration','MC','_dSInfo', 'dSf_Match', 'None'
    %     'dSr_modConfiguration','MC', '_dSInfo','dSr_Match', 'None'
    %     'dSeq_modConfiguration','MC','_dSInfo', 'dSeq_Match', 'None'
    %     'dCp_modConfiguration','MC','_dCpInfo', 'dCpeq_Match', 'None'
    %     'dCpf_modConfiguration','MC','_dCpInfo', 'dCpf_Match', 'None'
    %     'dCpr_modConfiguration','MC','_dCpInfo', 'dCpr_Match', 'None'
    %     'Tm_modConfiguration','MC','_TmInfo', 'Tm_Match', 'None'
    %     'TranscendentalTm_modConfiguration','MC','_TranscendentalTmInfo', 'TranscendentalTm_MatchWith_Cp', 'None'
    %     }
    %     strcat('Tm', num2str(T_hybrid), '_BindingEnergyConfigurationMatrix'),{
    %     'Kb_modConfiguration','MC', '_dKbInfo', 'Kb_Match', 'None'
    %     }
    %     'BasePairConfigurationMatrices',{
    %     'Nbp_modConfiguration','MC', '_BasePairInfo', 'Nbp_Match', 'None'
    %     'GCFraction_modConfiguration','MC', '_BasePairInfo', 'GCFraction_Match', 'None'
    %     'IsComplement_modConfiguration','MC', '_BasePairInfo', 'IsComplement_Match', 'None'
    %     'IsSelfComplement_modConfiguration','MC', '_BasePairInfo', 'IsSelfComplement_Match', 'None'
    %     }
    %     'BindingConfigurationMatrices_Uncertainty',{
    %     'dHfSR_modConfiguration','MC', '_Uncertainty_dHInfo','dHf_MatchSR', 'None'
    %     'dHfVar_modConfiguration','MC','_Uncertainty_dHInfo', 'dHf_MatchVar', 'None'
    %     'dHfVarWithCov_modConfiguration','MC','_Uncertainty_dHInfo', 'dHf_MatchVarWithCov', 'None'
    %     'dHrSR_modConfiguration','MC','_Uncertainty_dHInfo', 'dHr_MatchSR', 'None'
    %     'dHrVar_modConfiguration','MC', '_Uncertainty_dHInfo','dHr_MatchVar', 'None'
    %     'dHrVarWithCov_modConfiguration','MC','_Uncertainty_dHInfo', 'dHr_MatchVarWithCov', 'None'
    %     'dHeqSR_modConfiguration','MC', '_Uncertainty_dHInfo','dHeq_MatchSR', 'None'
    %     'dHeqVar_modConfiguration','MC','_Uncertainty_dHInfo', 'dHeq_MatchVar', 'None'
    %     'dHeqVarWithCov_modConfiguration','MC','_Uncertainty_dHInfo', 'dHeq_MatchVarWithCov', 'None'
    %     'dSfSR_modConfiguration','MC','_Uncertainty_dSInfo', 'dSf_MatchSR', 'None'
    %     'dSfVar_modConfiguration','MC','_Uncertainty_dSInfo', 'dSf_MatchVar', 'None'
    %     'dSfVarWithCov_modConfiguration','MC','_Uncertainty_dSInfo', 'dSf_MatchVarWithCov', 'None'
    %     'dSrSR_modConfiguration','MC','_Uncertainty_dSInfo', 'dSr_MatchSR', 'None'
    %     'dSrVar_modConfiguration','MC', '_Uncertainty_dSInfo','dSr_MatchVar', 'None'
    %     'dSrVarWithCov_modConfiguration','MC', '_Uncertainty_dSInfo','dSr_MatchVarWithCov', 'None'
    %     'dSeqSR_modConfiguration','MC','_Uncertainty_dSInfo', 'dSeq_MatchSR', 'None'
    %     'dSeqVar_modConfiguration','MC','_Uncertainty_dSInfo', 'dSeq_MatchVar', 'None'
    %     'dSeqVarWithCov_modConfiguration','MC','_Uncertainty_dSInfo', 'dSeq_MatchVarWithCov', 'None'
    %     'dCpfSR_modConfiguration','MC','_Uncertainty_dCpInfo', 'dCpf_MatchSR', 'None'
    %     'dCpfVar_modConfiguration','MC', '_Uncertainty_dCpInfo','dCpf_MatchVar', 'None'
    %     'dCpfVarWithCov_modConfiguration','MC','_Uncertainty_dCpInfo', 'dCpf_MatchVarWithCov', 'None'
    %     'dCprSR_modConfiguration','MC','_Uncertainty_dCpInfo', 'dCpr_MatchSR', 'None'
    %     'dCprVar_modConfiguration','MC','_Uncertainty_dCpInfo', 'dCpr_MatchVar', 'None'
    %     'dCprVarWithCov_modConfiguration','MC', '_Uncertainty_dCpInfo','dCpr_MatchVarWithCov', 'None'
    %     'dCpSR_modConfiguration','MC', '_Uncertainty_dCpInfo','dCpeq_MatchSR', 'None'
    %     'dCpVar_modConfiguration','MC','_Uncertainty_dCpInfo', 'dCpeq_MatchVar', 'None'
    %     'dCpVarWithCov_modConfiguration','MC', '_Uncertainty_dCpInfo','dCpeq_MatchVarWithCov', 'None'
    %     }
    % 
    %     };
    % saveMap = modSaveMap;
    % 
    % nGroups = size(saveMap,1);
    % nVarsPerGroup   = zeros(nGroups,1);
    % outSuffixList = strings(nGroups,1);
    % ViewTasks = [];
    % for g = 1:nGroups
    %     suffix = saveMap{g,1};
    %     mapping = saveMap{g,2};
    %     outSuffixList(g) = suffix;
    %     nVarsPerGroup(g)   = size(mapping,1);
    %     groupTasks = CATnWrapper({repmat({suffix},size(mapping,1),1) mapping},2);
    %     ViewTasks = [ViewTasks; groupTasks];
    % end
    % 
    % srcFile = @(suffix) fullfile(settings.FolderRootName, ['(' TranscriptName ')_' settings.rootName char(suffix) settings.designerName '.mat']);
    % outFile = @(suffix) fullfile(settings.FolderRootName, [TranscriptName '_' char(suffix) settings.designerName '.mat']);
    % 
    % [~,MaxSparseDim] = computer;
    % opts = struct();
    % opts.MaxSparseDim = MaxSparseDim;
    % opts.MaxReadGap = 1000;
    % opts.MaxReadExpansion = 2;
    % siteMappingContext = struct();
    % siteMappingContext.ID = "Site";
    % siteMappingContext.Storage = "mat";
    % siteMappingContext.Location = string(coordinate_struct_Mat);
    % siteMappingContext.File = string(coordinate_struct_Mat);
    % % Logical context field -> physical MAT variable
    % siteMappingContext.Fields = struct();
    % siteMappingContext.Fields.Row    = "Row_ID2";
    % siteMappingContext.Fields.P      = "Probe_ID2";
    % siteMappingContext.Fields.T      = "Target_ID2";
    % siteMappingContext.Fields.Strand = "Strand_ID2";
    % siteMappingContext.Fields.SPre  = "Site_ID2";
    % siteMappingContext.Fields.CPre  = "Config_ID2";
    % siteMappingContext.Fields.SPost = "Site_ID3";
    % siteMappingContext.Fields.CPost = "Config_ID3";
    % siteMappingContext.Fields.Ax = "Ax_ID2";
    % siteMappingContext.Fields.Bx = "Bx_ID2";
    % mCoordinates = matfile(coordinate_struct_Mat);
    % numProbes = double(max(mCoordinates.Probe_ID2,[],'all'));
    % numNames  = double(max(mCoordinates.Target_ID2,[],'all'));
    % maxSitePre  = double(max(mCoordinates.Site_ID2,[],'all'));
    % maxSitePost = double(max(mCoordinates.Site_ID3,[],'all'));
    % maxConfigPre  = double(max(mCoordinates.Config_ID2,[],'all'));
    % maxConfigPost = double(max(mCoordinates.Config_ID3,[],'all'));
    % siteMappingContext.Dims = struct();
    % siteMappingContext.Dims = struct();
    % siteMappingContext.Dims.P = numProbes;
    % siteMappingContext.Dims.T = numNames;
    % siteMappingContext.Dims.S = max(maxSitePre, maxSitePost);
    % siteMappingContext.Dims.C = max(maxConfigPre, maxConfigPost);
    % info = whos('-file',coordinate_struct_Mat,char(siteMappingContext.Fields.Row));
    % if isempty(info)
    %     error("Context row variable not found in '%s'.",coordinate_struct_Mat);
    % end
    % siteMappingContext.NRecords = prod(double(info.size));

    % CombinedList = struct();
    % CombinedList.Kb = Kb_Match_List; clear Kb_Match_List
    % CombinedList.dHeq = dHeq_Match_List; clear dHeq_Match_List
    % CombinedList.dSeq = dSeq_Match_List; clear dSeq_Match_List
    % CombinedList.dCpeq = dCpeq_Match_List; clear dCpeq_Match_List
    % CombinedList.dHf = dHf_Match_List; clear dHf_Match_List
    % CombinedList.dSf = dSf_Match_List; clear dSf_Match_List
    % CombinedList.dHr = dHr_Match_List; clear dHr_Match_List
    % CombinedList.dSr = dSr_Match_List; clear dSr_Match_List
    % CombinedList.Tm = Tm_Match_List; clear Tm_Match_List
    % CombinedList.Nbp = Nbp_Match_List; clear Nbp_Match_List
    % CombinedList.GCFraction = GCFraction_Match_List; clear GCFraction_Match_List
    % CombinedList.Cx = parallel.pool.Constant([reshape(mCoordinates.(siteMappingContext.Fields.Ax),[],1) reshape(mCoordinates.(siteMappingContext.Fields.Bx),[],1)]);
    % 
   %  requiredSourceFields = {'Kb','dHeq','dSeq','dCpeq','dHf','dSf','dHr','dSr','Tm','Nbp','GCFraction'};
   %  requiredTasks = find(ismember(ViewTasks(:,3),'MC').*ismember(ViewTasks(:,5),strcat(requiredSourceFields,'_Match')));
   % % requiredTasks = find(ismember(ViewTasks(:,5),strcat(requiredSourceFields,'_Match')));
   % 
   %  SourceFileInfo = struct();
   %  SourceFileInfo.Fields = struct();
   %  SourceFileInfo.SourceFile = struct();
   %  SourceFileInfo.MappingType = strings(0,length(requiredTasks));
   %  SourceFileInfo.ReductionFcn = strings(0,length(requiredTasks));
   %  SourceFileInfo.outputFile = strings(0,length(requiredTasks));
   %  SourceFileInfo.outputVar = strings(0,length(requiredTasks));
   %  SourceFileInfo.VarKey = strings(0,length(requiredTasks));
   %  for ijk = 1:length(requiredTasks)
   %      varKey = char(extractBefore(ViewTasks(requiredTasks(ijk),5),'_Match'));
   %      SourceFileInfo.Fields.(varKey) = char(ViewTasks(requiredTasks(ijk),5));
   %      SourceFileInfo.SourceFile.(varKey) = char(srcFile(ViewTasks(requiredTasks(ijk),4)));
   %      SourceFileInfo.VarKey(ijk) = convertCharsToStrings(varKey);
   %      SourceFileInfo.outputFile(ijk) = convertCharsToStrings(outFile(ViewTasks(requiredTasks(ijk),1)));
   %      SourceFileInfo.outputVar(ijk) = convertCharsToStrings(ViewTasks(requiredTasks(ijk),2));
   %      SourceFileInfo.MappingType(ijk) = convertCharsToStrings(ViewTasks(requiredTasks(ijk),3));
   %      SourceFileInfo.ReductionFcn(ijk) = convertCharsToStrings(ViewTasks(requiredTasks(ijk),6));
   %  end

    % ContextDataList = parallel.pool.Constant(@() unnested_materializeMappedContextFull(siteMappingContext,coordinate_struct_Mat,requiredContextFields,"mat",[],[]));
    % CombinedDataList = parallel.pool.Constant(@() unnested_materializeMappedContextFull(SourceFileInfo,[],requiredSourceFields,"mat",[],[]));   
    % 
    % for vvk = 1:numel(SourceFileInfo.VarKey)
    %     keyVariable = char(SourceFileInfo.VarKey(vvk));
    %     MappingType = char(SourceFileInfo.MappingType(vvk));
    %     corr_vkk = find(strcmp(SourceFileInfo.VarKey,keyVariable).*strcmp(SourceFileInfo.MappingType,MappingType));
    %     sourceFile = SourceFileInfo.SourceFile.(char(SourceFileInfo.VarKey(corr_vkk)));
    %     fieldName = char(SourceFileInfo.VarKey(corr_vkk));
    %     srcName = char(SourceFileInfo.Fields.(fieldName));
    %     if isfile(sourceFile)
    %         info = whos('-file',sourceFile,srcName);
    %         if isempty(info)
    %             error("Source variable not found in '%s'.",sourceFile);
    %         end
    %         eventRecordSizes = double(info.size);
    %     else
    %         CombinedDataList = parallel.pool.Constant(@() unnested_materializeMappedContextFull(SourceFileInfo,[],srcName,"mat",[],[]));
    %         keyVariable = char(SourceSpec.Variable);
    %         eventRecordSizes = size(CombinedDataList.Value.(keyVariable));
    %     end
    %     Spec.NBaseRecords = eventRecordSizes(1);
    %     Spec.NModels = eventRecordSizes(2);
    %     Spec.AppendModelDimension = Spec.NModels > 1;
    %     if (contains(MappingType,'C'))
    %         if Spec.NModels>1
    %             Dims = [siteMappingContext.Dims.P,siteMappingContext.Dims.T,siteMappingContext.Dims.S, siteMappingContext.Dims.C, Spec.NModels];
    %         else
    %             Dims = [siteMappingContext.Dims.P,siteMappingContext.Dims.T,siteMappingContext.Dims.S, siteMappingContext.Dims.C];
    %         end
    %     elseif (contains(MappingType,'R'))
    %         if Spec.NModels>1
    %             Dims = [siteMappingContext.Dims.P,siteMappingContext.Dims.T,siteMappingContext.Dims.S, Spec.NModels];
    %         else
    %             Dims = [siteMappingContext.Dims.P,siteMappingContext.Dims.T,siteMappingContext.Dims.S];
    %         end
    %     end
    %     Spec.Backend = planMappedSparseBackend(Dims,opts);
    %     Spec.Dims = Dims;
    %     Spec.SplitDim = Spec.Backend.SplitDim;
    %     X = getEventValues(siteMappingContext,SourceFileInfo, SourceFileInfo.SourceFile.(char(SourceFileInfo.VarKey(corr_vkk))),corr_vkk,Spec,opts);
    %     O = struct('File',SourceFileInfo.outputFile(corr_vkk),'Variable',SourceFileInfo.outputVar(corr_vkk));
    %     writeMappedNdSparseOutput(O,X)
    % end

    % catch ME
    %     % Display a comprehensive error summary
    %     fprintf(2, 'Error Type: %s\n', ME.identifier);
    %     fprintf(2, 'Message text: %s\n', ME.message);
    %     if ~isempty(ME.stack)
    %         fprintf(2, 'Failed in file "%s" (Function: %s) at Line %d.\n', ...
    %             ME.stack(1).file, ME.stack(1).name, ME.stack(1).line);
    %     end
    % end
end


%MolProbesAtEvents tells you probes at each event on target for each site;=
%  for T tells P and S
%An and Bn probably rederive SiteLoc  but has to be for DPS2
%MolN_Probes at event? number of probes at site S on target T
%  targetMatch = arrayfun(@(x) strrep(gene_table.Alignment{x}(3,:),'-','N'),1:size(gene_table,1),'UniformOutput',false);%slow not so slow
%     for i=DNA_IDs
%         for site=1:length(MolN_ProbesAtEvents{i})
%             for l=1:MolN_ProbesAtEvents{i}(site)
%                 PI = MolProbesAtEvents{i}{site}(l);
%                 currentEvent = Mol_ProbesAtEventsID{i}{site}(l);
%                 POGmod_Complement(PI,i,site) = F_DeltaGibson(targetMatch{currentEvent},seqrcomplement(lower(targetMatch{currentEvent})),SaltConcentration,T_hybrid,RemoveMisMatches);
%       rowz = find(strcmp(gene_table.Name,Names{u}));
%         Kb_Sub = Kb_Match(rowz);
%         Pn = gene_table.ProbeNum(rowz);%Might contain probes with repeats if probe binds site multiple times
%         An = gene_table.Ax(rowz);
%         Bn = gene_table.Bx(rowz);
%         Cn = [unique([An Bn]).'];
if (calcEnergyMatrix2)
    if (~settings.BLASTdna)
        POGmod_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        Kb_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        dCp_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        Tm_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods+1],0);
        Tm_Transcendental_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        dHeq_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        dSeq_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods],0);
        dHf_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods2],0);
        dSf_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods2],0);
        dHr_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods2],0);
        dSr_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3),N_methods2],0);
        Nbp_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3)],0);
        GCFraction_Complement = ndSparse.build([numNames,size(DoesProbeBindSite2,3)],0);
    else
        sequence_duplexes_thermo_generator_struct_Multi = struct();
        sequence_duplexes_thermo_generator_struct_Multi.Model{1} = F_NearestNeighbors_Parser_V2('Bres86','src/thirdparty/VarGibbs-4.1/P-BS86.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{2}  = F_NearestNeighbors_Parser_V2('Sant96','src/thirdparty/VarGibbs-4.1/AOP-SL96.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{3}  = F_NearestNeighbors_Parser_V2('Sant98','src/thirdparty/VarGibbs-4.1/AOP-SL98.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{4}   = F_NearestNeighbors_Parser_V2('Sugi96','src/thirdparty/VarGibbs-4.1/P-SG96.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{5}   = F_NearestNeighbors_Parser_V2('Sant04','src/thirdparty/VarGibbs-4.1/P-SL04.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{6}   = F_NearestNeighbors_Parser_V2('Allawi97','src/thirdparty/VarGibbs-4.1/P-AL97.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{7}   = F_NearestNeighbors_Parser_V2('Rejali21','src/thirdparty/VarGibbs-4.1/AOP-RJ21KE.par',[]);
        sequence_duplexes_thermo_generator_struct_Multi.Model{8}   = F_NearestNeighbors_Parser('Martins24','src/thirdparty/VarGibbs-4.1/AOP-OW04-69.par','src/thirdparty/VarGibbs-4.1/AOP-MM-60.par');
        sequence_duplexes_thermo_generator_struct_Multi.Model{9}   = F_NearestNeighbors_Parser_V2('Rissone25','src/thirdparty/VarGibbs-4.1/AOP-PR25.par',[]);
        sequence_duplexes_thermo_generator_structure = struct2table([sequence_duplexes_thermo_generator_struct_Multi.Model{:}]);

        %  DNA_Complementary_SeqInput1 = cellfun(@(x) strrep(x,'-','N'),targetMatch,'Un',0)';
        %DNA_Complementary_SeqInput2 = cellfun(@(x) seqrcomplement(strrep(x,'-','N')),targetMatch,'Un',0)';
        %unique_DNA_complementary_binding_seqs = unique([DNA_Complementary_SeqInput1; DNA_Complementary_SeqInput2;...
        %  cellfun(@seqreverse,[DNA_Complementary_SeqInput1; DNA_Complementary_SeqInput2],'Un',0)]);
        %DNA_Complementary_binding_seqs_dictionary = dictionary(convertCharsToStrings(unique_DNA_complementary_binding_seqs)',1:length(unique_DNA_complementary_binding_seqs));
        %DNA_Complementary_inverse_binding_seqs_dictionary = dictionary(1:length(unique_DNA_complementary_binding_seqs),convertCharsToStrings(unique_DNA_complementary_binding_seqs)');
        %DNA_Complementary_unique_Seq1_id_List = DNA_Complementary_binding_seqs_dictionary(convertCharsToStrings(DNA_Complementary_SeqInput1));
        %DNA_Complementary_unique_Seq2_id_List = DNA_Complementary_binding_seqs_dictionary(convertCharsToStrings(DNA_Complementary_SeqInput2));
        %seq_pair_ids_nonunique = [DNA_Complementary_unique_Seq1_id_List DNA_Complementary_unique_Seq2_id_List];
        %[unique_pair_ids,~,matched_unique_location] = unique(seq_pair_ids_nonunique,'rows');
        %unique_ordered_binding_paired_input_sequences = DNA_Complementary_inverse_binding_seqs_dictionary(unique_pair_ids);
        [targetUnique,~,Ci] = unique(targetMatch);
        currentEvent_Index_to_Unique_Index = dictionary(1:length(targetMatch),Ci');
        I_vector_ISL = cell2mat(arrayfun(@(i) cell2mat(arrayfun(@(x) i*ones(1,x),MolN_ProbesAtEvents{i},'Un',0)) ,reshape(DNA_IDs,1,[]),'Un',0));
        S_vector_ISL = cell2mat(arrayfun(@(i) cell2mat(arrayfun(@(x) x*ones(1,MolN_ProbesAtEvents{i}(x)),1:length(MolN_ProbesAtEvents{i}),'Un',0)) ,reshape(DNA_IDs,1,[]),'Un',0));
        L_vector_ISL = cell2mat(arrayfun(@(i) cell2mat(arrayfun(@(x) 1:x,MolN_ProbesAtEvents{i},'Un',0)),reshape(DNA_IDs,1,[]),'Un',0));
        PI_vector_ISL = arrayfun(@(x) MolProbesAtEvents{I_vector_ISL(x)}{S_vector_ISL(x)}(L_vector_ISL(x)),1:length(I_vector_ISL));
        Mol_ProbesAtEventsID_ISL = arrayfun(@(x) Mol_ProbesAtEventsID{I_vector_ISL(x)}{S_vector_ISL(x)}(L_vector_ISL(x)),1:length(I_vector_ISL));
        Unique_Indexed = currentEvent_Index_to_Unique_Index(Mol_ProbesAtEventsID_ISL);

        DNACompEQ_P_vector =struct('DNACompEQ_P_vector',cell(1,length(targetUnique)));
        DNACompEQ_T_vector =struct('DNACompEQ_T_vector',cell(1,length(targetUnique)));
        DNACompEQ_S_vector =struct('DNACompEQ_S_vector',cell(1,length(targetUnique)));
        DNACompEQ_M_vector =struct('DNACompEQ_M_vector',cell(1,length(targetUnique)));
        DNACompFR_P_vector =struct('DNACompFR_P_vector',cell(1,length(targetUnique)));
        DNACompFR_T_vector =struct('DNACompFR_T_vector',cell(1,length(targetUnique)));
        DNACompFR_S_vector =struct('DNACompFR_S_vector',cell(1,length(targetUnique)));
        DNACompFR_M_vector =struct('DNACompFR_M_vector',cell(1,length(targetUnique)));
        Kcomp_eq_vector =struct('Kcomp_eq_vector',cell(1,length(targetUnique)));
        dHcomp_eq_vector = struct('dHcomp_eq_vector',cell(1,length(targetUnique)));
        dScomp_eq_vector = struct('dScomp_eq_vector',cell(1,length(targetUnique)));
        dHcomp_f_vector = struct('dHcomp_f_vector',cell(1,length(targetUnique)));
        dScomp_f_vector = struct('dScomp_f_vector',cell(1,length(targetUnique)));
        dHcomp_r_vector =struct('dHcomp_r_vector',cell(1,length(targetUnique)));
        dScomp_r_vector = struct('dScomp_r_vector',cell(1,length(targetUnique)));
        dCpcomp_eq_vector = struct('dCpcomp_eq_vector',cell(1,length(targetUnique)));
        dGcomp_eq_vector = struct('dGcomp_eq_vector',cell(1,length(targetUnique)));
        dTmcomp_eq_vector = struct('dTmcomp_eq_vector',cell(1,length(targetUnique)));
        dTmTranscendentalcomp_eq_vector = struct('dTmTranscendentalcomp_eq_vector',cell(1,length(targetUnique)));
        Nbpcomp_eq_vector = struct('Nbpcomp_eq_vector',cell(1,length(targetUnique)));
        GCFractioncomp_eq_vector = struct('GCFractioncomp_eq_vector',cell(1,length(targetUnique)));

        PI_vector_ISL_List = parallel.pool.Constant(PI_vector_ISL);
        I_vector_ISL_List = parallel.pool.Constant(I_vector_ISL);
        S_vector_ISL_List = parallel.pool.Constant(S_vector_ISL);
        unique_ordered_comp_binding_input_sequences_List = parallel.pool.Constant(targetUnique);
        fprintf("Getting binding affinity of DNA probe targets complementary reactions")
        fprintf('\n')
        fprintf('\n')
        wb = parwaitbar(length(targetUnique),'WaitMessage', 'Computing');
        parfor unique_calc = 1:length(targetUnique)
            pause(0.1)
            [temp_dHeq, temp_dSeq, temp_dGeq, ...
                temp_dHf, temp_dSf, ~, ...
                temp_dHr, temp_dSr, ~,temp_dCpeq,temp_dTm,temp_dTm_Transcendental,temp_Nbp,temp_GCFraction] = ...
                F_DeltaGibson_V3(char(unique_ordered_comp_binding_input_sequences_List.Value(unique_calc)),seqrcomplement(char(unique_ordered_comp_binding_input_sequences_List.Value(unique_calc))),SaltConcentration,T_hybrid,PrimerConcentration,sequence_duplexes_thermo_generator_structure);
            comp_locs = find(Unique_Indexed==unique_calc);
            if (~isempty(comp_locs))
                DNACompEQ_P_vector(unique_calc).DNACompEQ_P_vector = repmat(PI_vector_ISL_List.Value(comp_locs),[1 N_methods])';
                DNACompEQ_T_vector(unique_calc).DNACompEQ_T_vector = repmat(I_vector_ISL_List.Value(comp_locs),[1 N_methods])';
                DNACompEQ_S_vector(unique_calc).DNACompEQ_S_vector = repmat(S_vector_ISL_List.Value(comp_locs),[1 N_methods])';
                DNACompEQ_M_vector(unique_calc).DNACompEQ_M_vector = repelem((1:N_methods)',length(comp_locs),1);
                DNACompFR_P_vector(unique_calc).DNACompFR_P_vector = repmat(PI_vector_ISL_List.Value(comp_locs),[1 N_methods2])';
                DNACompFR_T_vector(unique_calc).DNACompFR_T_vector = repmat(I_vector_ISL_List.Value(comp_locs),[1 N_methods2])';
                DNACompFR_S_vector(unique_calc).DNACompFR_S_vector = repmat(S_vector_ISL_List.Value(comp_locs),[1 N_methods2])';
                DNACompFR_M_vector(unique_calc).DNACompFR_M_vector = repelem((1:N_methods2)',length(comp_locs),1);
                Kcomp_eq_vector(unique_calc).Kcomp_eq_vector = repelem(exp(-temp_dGeq/(kb*(T_hybrid+273.15))),length(comp_locs),1);
                dGcomp_eq_vector(unique_calc).dGcomp_eq_vector = repelem(temp_dGeq,length(comp_locs),1);
                dTmcomp_eq_vector(unique_calc).dTmcomp_eq_vector = repelem(temp_dTm',length(comp_locs),1);
                dTmTranscendentalcomp_eq_vector(unique_calc).dTmTranscendentalcomp_eq_vector = repelem(temp_dTm_Transcendental,length(comp_locs),1);
                dHcomp_eq_vector(unique_calc).dHcomp_eq_vector = repelem(temp_dHeq,length(comp_locs),1);
                dScomp_eq_vector(unique_calc).dScomp_eq_vector = repelem(temp_dSeq,length(comp_locs),1);
                dHcomp_f_vector(unique_calc).dHcomp_f_vector = repelem(temp_dHf,length(comp_locs),1);
                dScomp_f_vector(unique_calc).dScomp_f_vector = repelem(temp_dSf,length(comp_locs),1);
                dHcomp_r_vector(unique_calc).dHcomp_r_vector = repelem(temp_dHr,length(comp_locs),1);
                dScomp_r_vector(unique_calc).dScomp_r_vector = repelem(temp_dSr,length(comp_locs),1);
                dCpcomp_eq_vector(unique_calc).dCpcomp_eq_vector = repelem(temp_dCpeq,length(comp_locs),1);
                Nbpcomp_eq_vector(unique_calc).Nbpcomp_eq_vector = repelem(temp_Nbp,length(comp_locs),1);
                GCFractioncomp_eq_vector(unique_calc).GCFractioncomp_eq_vector = repelem(temp_GCFraction,length(comp_locs),1);
            end
            progress(wb);
        end
        delete(wb);
        fprintf('\n')
        fprintf('\n')
        DNACompEQ_P_vector = vertcat(DNACompEQ_P_vector(:).DNACompEQ_P_vector);
        DNACompEQ_T_vector = vertcat(DNACompEQ_T_vector(:).DNACompEQ_T_vector);
        DNACompEQ_S_vector = vertcat(DNACompEQ_S_vector(:).DNACompEQ_S_vector);
        DNACompEQ_M_vector = vertcat(DNACompEQ_M_vector(:).DNACompEQ_M_vector);
        DNACompFR_P_vector = vertcat(DNACompFR_P_vector(:).DNACompFR_P_vector);
        DNACompFR_T_vector = vertcat(DNACompFR_T_vector(:).DNACompFR_T_vector);
        DNACompFR_S_vector = vertcat(DNACompFR_S_vector(:).DNACompFR_S_vector);
        DNACompFR_M_vector = vertcat(DNACompFR_M_vector(:).DNACompFR_M_vector);
        Kcomp_eq_vector = vertcat(Kcomp_eq_vector(:).Kcomp_eq_vector);
        dGcomp_eq_vector = vertcat(dGcomp_eq_vector(:).dGcomp_eq_vector);
        dHcomp_eq_vector = vertcat(dHcomp_eq_vector(:).dHcomp_eq_vector);
        dScomp_eq_vector = vertcat(dScomp_eq_vector(:).dScomp_eq_vector);
        dCpcomp_eq_vector = vertcat(dCpcomp_eq_vector(:).dCpcomp_eq_vector);
        dHcomp_f_vector = vertcat(dHcomp_f_vector(:).dHcomp_f_vector);
        dScomp_f_vector = vertcat(dScomp_f_vector(:).dScomp_f_vector);
        dHcomp_r_vector = vertcat(dHcomp_r_vector(:).dHcomp_r_vector);
        dScomp_r_vector = vertcat(dScomp_r_vector(:).dScomp_r_vector);
        dTmcomp_eq_vector = vertcat(dTmcomp_eq_vector(:).dTmcomp_eq_vector);
        Nbpcomp_eq_vector = vertcat(Nbpcomp_eq_vector(:).Nbpcomp_eq_vector);
        GCFractioncomp_eq_vector = vertcat(GCFractioncomp_eq_vector(:).GCFractioncomp_eq_vector);

        DNACompEQ_PTSM_vector = [DNACompEQ_P_vector DNACompEQ_T_vector DNACompEQ_S_vector DNACompEQ_M_vector];
        DNACompFR_PTSM_vector = [DNACompFR_P_vector DNACompFR_T_vector DNACompFR_S_vector DNACompFR_M_vector];
        Kb_Complement = ndSparse.build(DNACompEQ_PTSM_vector,Kcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        POGmod_Complement = ndSparse.build(DNACompEQ_PTSM_vector,dGcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        dHeq_Complement = ndSparse.build(DNACompEQ_PTSM_vector,dHcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        dSeq_Complement = ndSparse.build(DNACompEQ_PTSM_vector,dScomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        dCp_Complement = ndSparse.build(DNACompEQ_PTSM_vector,dCpcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        Nbp_Complement= ndSparse.build(DNACompEQ_PTSM_vector,Nbpcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods3]);
        GCFraction_Complement= ndSparse.build(DNACompEQ_PTSM_vector,GCFractioncomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods3]);
        Tm_Complement= ndSparse.build(DNACompEQ_PTSM_vector,dTmcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods3]);
        Tm_Transcendental_Complement = ndSparse.build(DNACompEQ_PTSM_vector,dTmTranscendentalcomp_eq_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods]);
        dHf_Complement = ndSparse.build(DNACompFR_PTSM_vector,dHcomp_f_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods2]);
        dSf_Complement = ndSparse.build(DNACompFR_PTSM_vector,dScomp_f_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods2]);
        dHr_Complement = ndSparse.build(DNACompFR_PTSM_vector,dHcomp_r_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods2]);
        dSr_Complement = ndSparse.build(DNACompFR_PTSM_vector,dScomp_r_vector,[size(probes,1),numNames,size(DoesProbeBindSite2,3),N_methods2]);

        Kb_Complement = squeeze(max(Kb_Complement,[],1));
        POGmod_Complement = squeeze(min(POGmod_Complement,[],1));
        dHeq_Complement = squeeze(min(dHeq_Complement,[],1));
        dHf_Complement = squeeze(min(dHf_Complement,[],1));
        dHr_Complement = squeeze(min(dHr_Complement,[],1));
        Nbp_Complement = squeeze(max(Nbp_Complement,[],1));
        GCFraction_Complement = squeeze(max(GCFraction_Complement,[],1));

        [~,Tvec,Svec,Mvec] = ind2sub(size(Tm_Complement),find(Tm_Complement~=0));
        [G,ID1,ID2,ID3] = findgroups([Tvec Svec Mvec]);
        V = Tm_Complement(find(Tm_Complement~=0));
        Tm_mean = accumarray(G, full(V), [max(G), 1], @mean, Inf);
        Tm_Complement = ndSparse.build([ID1 ID2 ID3],Tm_mean,[numNames,size(DoesProbeBindSite2,3),N_methods3]);
        [~,Tvec,Svec,Mvec] = ind2sub(size(dSeq_Complement),find(dSeq_Complement~=0));
        [G,ID1,ID2,ID3] = findgroups(Tvec, Svec, Mvec);
        V = dSeq_Complement(dSeq_Complement~=0);
        Seq_min = accumarray(G, full(V), [max(G), 1], @max, Inf);
        dSeq_Complement = ndSparse.build([ID1 ID2 ID3],Seq_min,[numNames,size(DoesProbeBindSite2,3),N_methods]);
        [~,Tvec,Svec,Mvec] = ind2sub(size(dSf_Complement),find(dSf_Complement~=0));
        [G,ID1,ID2,ID3] = findgroups(Tvec, Svec, Mvec);
        V = dSf_Complement(dSf_Complement~=0);
        Sf_min = accumarray(G, full(V), [max(G), 1], @max, Inf);
        dSf_Complement = ndSparse.build([ID1 ID2 ID3],Sf_min,[numNames,size(DoesProbeBindSite2,3),N_methods2]);
        [~,Tvec,Svec,Mvec] = ind2sub(size(dSr_Complement),find(dSr_Complement~=0));
        [G,ID1,ID2,ID3] = findgroups(Tvec,Svec,Mvec);
        V = dSr_Complement(dSr_Complement~=0);
        Sr_min = accumarray(G, full(V), [max(G), 1], @max, Inf);
        dSr_Complement = ndSparse.build([ID1 ID2 ID3],Sr_min,[numNames,size(DoesProbeBindSite2,3),N_methods2]);
        if (nnz(Cp_Complement)>0)
            [~,Tvec,Svec,Mvec] = ind2sub(size(dCp_Complement),find(dCp_Complement~=0));
            [G,ID1,ID2,ID3] = findgroups(Tvec,Svec,Mvec);
            V = dCp_Complement(dCp_Complement~=0);
            Cp_min = accumarray(G, full(V), [max(G), 1], @max, 0);
            dCp_Complement = ndSparse.build([ID1 ID2 ID3],Cp_min,[numNames,size(DoesProbeBindSite2,3),N_methods2]);
        else
            dCp_Complement = squeeze(max(dCp_Complement,[],1));
        end
    end
    save([settings.FolderRootName filesep '(' TranscriptName  ')_Tm' num2str(T_hybrid) '_BindingEnergyMatrix2' settings.designerName '.mat'],'POGmod_Complement','Kb_Complement','-v7.3')
    save([settings.FolderRootName filesep '(' TranscriptName ')_BindingMatrices2' settings.designerName '.mat'],'dHeq_Complement','dSeq_Complement','dHf_Complement','dSf_Complement','dHr_Complement','dSr_Complement','Tm_Complement','Tm_Transcendental_Complement','dCp_Complement','-v7.3')
    save([settings.FolderRootName filesep '(' TranscriptName ')_BasePairMatrices2' settings.designerName '.mat'],'Nbp_Complement','GCFraction_Complement','-v7.3')
end

end
