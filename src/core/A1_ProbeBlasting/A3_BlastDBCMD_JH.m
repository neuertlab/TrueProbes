function [RNAdbParser, DNAdbParser] = A3_BlastDBCMD_JH(settings,gene_table)
%% This takes input data and gets flanking sequence of blast hits in blastdb
DNAdbParser = [];
RNAdbParser = [];
BitScore_Function = @(L,K,S0) (L*S0-log(K))/log(2);
if ~isfield(settings,'GeneTableIndexGenerationParameters')
    settings.GeneTableIndexGenerationParameters = NoFieldDefaultParameterValue('GeneTableIndexGenerationParameters');
end
if ~isfield(settings,'clusterProfile')
    settings.clusterProfile = NoFieldDefaultParameterValue('clusterProfile');
end
if ~isfield(settings,'parquetReadSize')
    settings.parquetReadSize = NoFieldDefaultParameterValue('parquetReadSize');
end
doFlankCalc = settings.ComputeFlankingInfo;
runDNA = settings.BLASTdna;
runRNA = settings.BLASTrna;
most_recent_num_local = settings.num_parpool_local;
designerName = settings.designerName;
FolderRootName = settings.FolderRootName;
TranscriptName = settings.GeneName;
Organism = settings.Organism;
targetBatchSize = settings.TargetBatchSize;
parquetReadSize = settings.parquetReadSize;
minHomologySize = settings.MinHomologySearchTargetSize;
maxExpectValue = settings.MaxExpectValue;
minBitScore = settings.MinBitScore;
SEQdbRoot = settings.SEQdbRoot;
[Lambda, Kappa] = Lookup_blastn_ScoreParameters(settings);
isGeneTableEmpty = isempty(gene_table);
if (settings.clusterStatus)
    most_recent_num = double(string(getenv('SLURM_JOB_CPUS_PER_NODE')));
else
    most_recent_num = most_recent_num_local;
end
A1_MakeBlastDB_JH(settings)
if (isKey(settings.LocRoot_FASTA,Organism))
    if (runDNA)
        db1 = char(settings.LocBLASTDB_DNA(Organism));
    end
    if (runRNA)
        db2 = char(settings.LocBLASTDB_RNA(Organism));
    end
else
    if (runDNA)
        db1 = char(settings.specificBlastDatabase);
    end
    if (runRNA)
        db2 = char(settings.specificBlastDatabase2);
    end
end
if (ismac)
    system('ulimit -n 65536');
end
if (runDNA)
    BLASTdb_DNAexists = isfile(strcat(db1,'.nsq'));
else
    BLASTdb_DNAexists = 1;
end
if (runRNA)
    BLASTdb_RNAexists = isfile(strcat(db2,'.nsq'));
else
    BLASTdb_RNAexists = 1;
end
if (doFlankCalc || runDNA&&~runRNA || runRNA&&~runDNA)
    if ~isGeneTableEmpty
        gene_table = sortrows(gene_table,[7 6],'ascend');
        gene_table = gene_table(gene_table.Match>=minHomologySize,:);
        gene_table = gene_table(gene_table.Expect<=maxExpectValue,:);
        gene_table = gene_table(BitScore_Function(Lambda,Kappa,gene_table.Score)>=minBitScore,:);
        uniqueNamesZ = unique(convertCharsToStrings(gene_table.Name));clear gene_table
    else
        gene_table_FileDataStoreFolder = fullfile(settings.FolderRootName,['(' settings.GeneName ')_' settings.rootName '_' settings.designerName '_gene_hit_table_FileDataStore']);
        if exist(gene_table_FileDataStoreFolder,'dir')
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
            ds = parquetDatastore(gene_table_FileDataStoreFolder);
            ds.Files = sort(ds.Files);
            pds_files = sort(string(ds.Files));
            uniqueNameIndexParts = cell(1,numel(pds_files));
            fprintf("getting hit names from parquet file")
            fprintf('\n')
            fprintf('\n')
            wb = parwaitbar(numel(pds_files),'WaitMessage', 'Converting');
            parfor FileID = 1:numel(pds_files)
                pause(0.1)
                uniqueNamePartTable = [];
                pds = parquetDatastore(pds_files(FileID));
                pds.ReadSize = parquetReadSize;
                PartID = uint32(0);
                while hasdata(pds)
                    PartID = PartID + uint32(1);
                    [T,info] = read(pds);
                    keep = T.Match >= minHomologySize;
                    keep = keep & (T.Expect<=maxExpectValue);
                    keep = keep & (BitScore_Function(Lambda,Kappa,T.Score)>=minBitScore);
                    T = T(keep,:);
                    [uniquePartName,read_ia,~] = unique(convertCharsToStrings(T.Name));
                    uniqueNamePartTable = [uniqueNamePartTable;...
                        table(...
                        PartID+zeros(length(uniquePartName),1,'uint32'),...
                        uint16(FileID)+zeros(length(uniquePartName),1,'uint16'),...
                        uint16(info.RowGroups)+zeros(length(uniquePartName),1,'uint16'),...
                        T.Name(read_ia),...
                        'VariableNames',{'PartID','FileID','RowGroupID','Name'})];
                end
                uniqueNameIndexParts{FileID} = uniqueNamePartTable;
                progress(wb);
            end
            wb.delete();clear uniqueNamePartTable
            NameIndexTable = vertcat(uniqueNameIndexParts{:});clear uniqueNameIndexParts
            uniqueNamesZ = unique(convertCharsToStrings(NameIndexTable.Name));clear NameIndexTable
        else
            fprintf("WARNING: Requires Parquet File but Folder does not exist will require using blastdbcmd");
            uniqueNamesZ = [];
        end
    end
end
isUniqueNamesEmpty = isempty(uniqueNamesZ);
if (or(BLASTdb_DNAexists,BLASTdb_RNAexists))
    FNAFiles_FNA = dir([SEQdbRoot '**/*.fna']);
    FNAFiles_FA = dir([SEQdbRoot '**/*.fa']);
    FNAFiles_FASTA = dir([SEQdbRoot '**/*.fasta']);
    FNAFiles_FRN = dir([SEQdbRoot '**/*.frn']);
    if (~isempty(FNAFiles_FNA)&&~isempty(FNAFiles_FA))
        FNAFiles_1 = cat(1,FNAFiles_FNA,FNAFiles_FA);
    elseif (~isempty(FNAFiles_FNA))
        FNAFiles_1 = FNAFiles_FNA;
    elseif (~isempty(FNAFiles_FA))
        FNAFiles_1 = FNAFiles_FA;
    else
        FNAFiles_1 = [];
    end
    if (~isempty(FNAFiles_FASTA)&&~isempty(FNAFiles_FRN))
        FNAFiles_2 = cat(1,FNAFiles_FASTA,FNAFiles_FRN);
    elseif (~isempty(FNAFiles_FASTA))
        FNAFiles_2 = FNAFiles_FNA;
    elseif (~isempty(FNAFiles_FRN))
        FNAFiles_2 = FNAFiles_FRN;
    else
        FNAFiles_2 = [];
    end
    if (~isempty(FNAFiles_1)&&~isempty(FNAFiles_2))
        FNAFiles = cat(1,FNAFiles_1,FNAFiles_2);
    elseif (~isempty(FNAFiles_1))
        FNAFiles = FNAFiles_1;
    elseif (~isempty(FNAFiles_2))
        FNAFiles = FNAFiles_2;
    else
        FNAFiles = [];
    end
    if (~isempty(FNAFiles))
        FNAFileLoc = cell(1,length(FNAFiles));
        BioIFobj = cell(1,length(FNAFiles));
        BioKeys = cell(1,length(FNAFiles));
        for k=1:length(FNAFiles)
            FNAFileLoc{k} = strcat(FNAFiles(k).folder,filesep,FNAFiles(k).name);
            BioIFobj{k} = BioIndexedFile('FASTA',FNAFileLoc{k});
            BioIFobj{k}.Interpreter = @(x)fastaread(x,'TRIMHEADERS',false);
            BioKeys{k}{:} = getKeys(BioIFobj{k});
        end
    else
        msg = strcat('Error. There must be FASTA DNA type files in the Root FASTA Folder location: ',SEQdbRoot);
        error(msg)
    end
    strand_dict = dictionary(["plus" "minus"],1:2);
    if (runDNA)
        if (BLASTdb_DNAexists)
            if (~runRNA && ~isUniqueNamesEmpty)
                 DNAdbParser = uniqueNamesZ;
            else
                outputDNAdb_sseqids = strcat(settings.FolderRootName,filesep, 'BLASTdb_DNA_sseqids.txt');
                dbtype ="nucl";
                if (strcmp(filesep,'/'))
                    inputDatabaseDNA = db1;
                else
                    inputDatabaseDNA = strcat(strrep(db1,'/',filesep));
                end
                if (~isfile(outputDNAdb_sseqids))
                    outfmt = '%i | %l | %a | %t';
                    fprintf("Getting DNA BLAST database sseqids and header names")
                    fprintf('\n')
                    fprintf('\n')
                    if (ispc)
                        args_DNAparser = sprintf('%s -db %s -entry all -dbtype %s -out %s -outfmt %s', "blastdbcmd",inputDatabaseDNA, dbtype,outputDNAdb_sseqids,strcat('"',outfmt,'"'));
                    else
                        args_DNAparser = sprintf('%s -db %s -entry all -dbtype %s -out %s -outfmt %s', "blastdbcmd",inputDatabaseDNA, dbtype,strcat(char(39),outputDNAdb_sseqids,char(39)),strcat('"',outfmt,'"'));
                    end
                    [status,msg] = system(args_DNAparser);
                    if status
                        fprintf(msg)
                        fprintf('\n')
                        fprintf('\n')
                    end
                end
                fprintf('Checked DNA BLAST database sseqids and header names')
                fprintf('\n')
                fprintf('\n')
                DNAdb_sseqids_optsFile = detectImportOptions(outputDNAdb_sseqids,'FileType','delimitedtext','Delimiter',' | ');
                DNAdb_sseqids_optsFile.VariableNames = {'sseqid','seqlength','AccessionNumber','Name'};
                DNAdb_sseqids_Table = readtable(outputDNAdb_sseqids,DNAdb_sseqids_optsFile);
                if (sum(contains(DNAdb_sseqids_Table.sseqid,'BL_ORD_ID'))>0)
                    sseqids_preserved = 0;
                else
                    sseqids_preserved = 1;
                end
                if sseqids_preserved
                    DNAdbParser = join(convertCharsToStrings(table2array(DNAdb_sseqids_Table(:,3:4)))," ");
                else
                    DNAdbParser = convertCharsToStrings(table2array(DNAdb_sseqids_Table(:,'Name')));
                end
            end
        end
    end
    if (runRNA)
        if (BLASTdb_RNAexists)
            if (~runDNA && ~isUniqueNamesEmpty)
                RNAdbParser = uniqueNamesZ;
            else
                outputRNAdb_sseqids = strcat(settings.FolderRootName,filesep, 'BLASTdb_RNA_sseqids.txt');
                dbtype ="nucl";
                if (strcmp(filesep,'/'))
                    inputDatabaseRNA = db2;
                else
                    inputDatabaseRNA = strcat(strrep(db2,'/',filesep));
                end
                if (~isfile(outputRNAdb_sseqids))
                    outfmt = '%i | %l | %a | %t';
                    fprintf("Getting RNA BLAST database sseqids and header names")
                    fprintf('\n')
                    fprintf('\n')
                    if (ispc)
                        args_RNAparser = sprintf('%s -db %s -entry all -dbtype %s -out %s -outfmt %s', "blastdbcmd",inputDatabaseRNA, dbtype,outputRNAdb_sseqids,strcat('"',outfmt,'"'));
                    else
                        args_RNAparser = sprintf('%s -db %s -entry all -dbtype %s -out %s -outfmt %s', "blastdbcmd",inputDatabaseRNA, dbtype,strcat(char(39),outputRNAdb_sseqids,char(39)),strcat('"',outfmt,'"'));
                    end
                    [status,msg] = system(args_RNAparser);
                    if status
                        fprintf(msg)
                        fprintf('\n')
                        fprintf('\n')
                    end
                end
                fprintf('Checked RNA BLAST database sseqids and header names')
                fprintf('\n')
                fprintf('\n')
                %message = strcat('blastdbcmd -db', " ",inputDatabaseRNA,' -entry'," ",'''','gnl|BL_ORD_ID|23','''')
                RNAdb_sseqids_optsFile = detectImportOptions(outputRNAdb_sseqids,'FileType','delimitedtext','Delimiter',' | ');
                RNAdb_sseqids_optsFile.VariableNames = {'sseqid','seqlength','AccessionNumber','Name'};
                RNAdb_sseqids_Table = readtable(outputRNAdb_sseqids,RNAdb_sseqids_optsFile);
                if (sum(contains(RNAdb_sseqids_Table.sseqid,'BL_ORD_ID'))>0)
                    sseqids_preserved = 0;
                else
                    sseqids_preserved = 1;
                end
                if sseqids_preserved
                    RNAdbParser = join(convertCharsToStrings(table2array(RNAdb_sseqids_Table(:,3:4)))," ");
                else
                    RNAdbParser = convertCharsToStrings(table2array(RNAdb_sseqids_Table(:,'Name')));
                end
            end
        end
    end
end
ProbeDesignBookmarkFile = fullfile(settings.FolderRootName,[settings.FolderName settings.designerName '_bookmark.json']);
if (~isfile(ProbeDesignBookmarkFile))    
    % fprintf("Bookmark File not found checking if TrueProbes should uses full or datastores")
    % fprintf('\n')
    % fprintf('\n')
    bookmarkState = struct();
    bookmarkState.LastUpdated = datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss');
    bookmarkState.ProcessedSteps = {};
    bookmarkState.BLASTING.useDatastore = false;
    bookmarkState.BLASTING.useFullMemory = false;
    bookmarkState.BLASTING.isComplete = false;
    if ~isGeneTableEmpty
        bookmarkState.BLASTING.useFullMemory = true;
        bookmarkState.BLASTING.isComplete = true;
    else
        gene_table_FileDataStoreFolder = fullfile(settings.FolderRootName, ['(' TranscriptName ')_' settings.rootName '_' settings.designerName '_gene_hit_table_FileDataStore']);
        if exist(gene_table_FileDataStoreFolder,'dir')
            bookmarkState.BLASTING.useDatastore = true;
            bookmarkState.BLASTING.isComplete = true;
        end
    end
    % 2. Encode and write to disk
    encodedJSON = jsonencode(bookmarkState,'PrettyPrint',true);
    fid = fopen(ProbeDesignBookmarkFile, 'w');
    fprintf(fid, '%s', encodedJSON);
    fclose(fid);
else % 1. Read and decode bookmark state
    bookmarkState_JSON = fileread(ProbeDesignBookmarkFile);
    bookmarkState = jsondecode(bookmarkState_JSON);
end
if (~ismember('DBPARSER_complete',bookmarkState.ProcessedSteps))
    bookmarkState.ProcessedSteps = [bookmarkState.ProcessedSteps; {'DBPARSER_complete'}];
end
bookmarkState.dbParser.isComplete = true;
bookmarkState.dbParser.RNA = RNAdbParser;
bookmarkState.dbParser.DNA = DNAdbParser;
updatedJSON = jsonencode(bookmarkState, 'PrettyPrint', true);
fid = fopen(ProbeDesignBookmarkFile, 'w');
fprintf(fid, '%s', updatedJSON);
fclose(fid);
end

