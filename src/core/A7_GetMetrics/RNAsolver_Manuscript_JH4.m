function ModelMetrics = RNAsolver_Manuscript_JH4(Pset,settings,probes,ExpressionMatrix_nTPM,DoesProbeBindSite,...
    OFF_IDs,ON_IDs_specific,ON_IDs_agnostic,DNA_IDs,NonDNA_IDs,Names,...
    dHeq_mod,dSeq_mod,dCp_mod,Nbp_mod,GCFraction_mod,...
    dHeq_Complement,dSeq_Complement,dCp_Complement,Nbp_Complement,GCFraction_Complement,...
    Cvec)
%% This function computes the metrics for RNA-FISH performance.
% The function simulates probe binding dynamics to model probe
% equilibrium binding under a variety of conditions. Varying by
% temperature, expression, probe concentration, etc.
% The distribution of probes bound targets is computed and is
% used to generate confusion matrix metrics, of probe performance.

if isfield(settings,'N_Fluorophores')
    N_Fluorophores = settings.N_Fluorophores;
else
    N_Fluorophores = 1;
end

if isfield(settings,'computeMultiFluorophoreLabelingStatistics')
    computeMultiFluorophoreLabelingStatistics = settings.computeMultiFluorophoreLabelingStatistics;
else
    computeMultiFluorophoreLabelingStatistics = NoFieldDefaultParameterValue('computeMultiFluorophoreLabelingStatistics');
end
if isfield(settings,'computeMultiFluorophoreLabelingStatistics')
    computeMultiFluorophoreLabelingPMFstatistics = settings.computeMultiFluorophoreLabelingPMFstatistics;
else
    computeMultiFluorophoreLabelingPMFstatistics = NoFieldDefaultParameterValue('computeMultiFluorophoreLabelingPMFstatistics');
end
if isfield(settings,'computeConfusionStatistics')
    computeConfusionStatistics = settings.computeConfusionStatistics;
else
    computeConfusionStatistics = NoFieldDefaultParameterValue('computeConfusionStatistics');
end
if isfield(settings,'computeIntensityStatistics')
    computeIntensityStatistics = settings.computeIntensityStatistics;
else
    computeIntensityStatistics = NoFieldDefaultParameterValue('computeIntensityStatistics');
end
if isfield(settings,'computeSignalStatistics')
    computeSignalStatistics = settings.computeSignalStatistics;
else
    computeSignalStatistics = NoFieldDefaultParameterValue('computeSignalStatistics');
end
if isfield(settings,'computeThresholdStatistics')
    computeThresholdStatistics = settings.computeThresholdStatistics;
else
    computeThresholdStatistics = NoFieldDefaultParameterValue('ComputeThresholdStatistics');
end
if isfield(settings,'Formamide_Tm_ShiftRate_Percent')
    k_FormamidePct = settings.Formamide_Tm_ShiftRate_Percent;
else
    k_FormamidePct = NoFieldDefaultParameterValue('Formamide_Tm_ShiftRate_Percent');
end
if isfield(settings,'DMSO_Tm_ShiftRate_Percent')
    k_DMSO = settings.DMSO_Tm_ShiftRate_Percent;
else
    k_DMSO = NoFieldDefaultParameterValue('DMSO_Tm_ShiftRate_Percent');
end
if isfield(settings,'Urea_Tm_ShiftRate_Molar')
    k_Urea = settings.Urea_Tm_ShiftRate_Molar;
else
    k_Urea = NoFieldDefaultParameterValue('Urea_Tm_ShiftRate_Molar');
end

if isfield(settings,'Formamide_Tm_ShiftRate_Molar_ProbeGC_Slope')
    k_Formamide_M_GC_Slope = settings.Formamide_Tm_ShiftRate_Molar_ProbeGC_Slope;
else
    k_Formamide_M_GC_Slope = NoFieldDefaultParameterValue('Formamide_Tm_ShiftRate_Molar_ProbeGC_Slope');
end
if isfield(settings,'Formamide_Tm_ShiftRate_Molar_ProbeGC_Intercept')
    k_Formamide_M_GC_Intercept = settings.Formamide_Tm_ShiftRate_Molar_ProbeGC_Intercept;
else
    k_Formamide_M_GC_Intercept = NoFieldDefaultParameterValue('Formamide_Tm_ShiftRate_Molar_ProbeGC_Intercept');
end
k_Formamide_M = @(fGC) -(k_Formamide_M_GC_Slope*fGC + k_Formamide_M_GC_Intercept);
if isfield(settings,'ReferenceSpotThresholdParameterFile')
    ReferenceSpotThresholdParameterFile = settings.ReferenceSpotThresholdParameterFile;
else
    ReferenceSpotThresholdParameterFile = NoFieldDefaultParameterValue('ReferenceSpotThresholdParameterFile');
end
if (isfile(ReferenceSpotThresholdParameterFile))
    load(ReferenceSpotThresholdParameterFile,'TrueSpotDefaultThParameters');
    loaded_TrueSpot_default_params = 1;
else
    loaded_TrueSpot_default_params = 0;
end
if isfield(settings,'ReferenceSpotImageSummaryFile')
    ReferenceSpotImageSummaryFile = settings.ReferenceSpotImageSummaryFile;
else
    ReferenceSpotImageSummaryFile = NoFieldDefaultParameterValue('ReferenceSpotImageSummaryFile');
end
optsRefImageSpecs = detectImportOptions(ReferenceSpotImageSummaryFile,'FileType','delimitedtext');
RefImageSpecs = tdfread(ReferenceSpotImageSummaryFile,'\t',optsRefImageSpecs);







if isfield(settings,'HybridizationBuffer_FormamideMethod')
    FormamideMethod = settings.HybridizationBuffer_FormamideMethod;
else
    FormamideMethod = NoFieldDefaultParameterValue('HybridizationBuffer_FormamideMethod');
end




if isfield(settings,'HybridizationBuffer_Urea_Molarity')
    UreaConc = settings.HybridizationBuffer_Urea_Molarity;
else
    UreaConc = NoFieldDefaultParameterValue('HybridizationBuffer_Urea_Molarity');
end
if isfield(settings,'HybridizationBuffer_Formamide_Molarity')
    FormamideConc = settings.HybridizationBuffer_Formamide_Molarity;
else
    FormamideConc = NoFieldDefaultParameterValue('HybridizationBuffer_Formamide_Molarity');
end
if isfield(settings,'HybridizationBuffer_Formamide_Percentage')
    PercentFormamide = settings.HybridizationBuffer_Formamide_Percentage;
else
    PercentFormamide = NoFieldDefaultParameterValue('HybridizationBuffer_Formamide_Percentage');
end
if isfield(settings,'HybridizationBuffer_DMSO_Percentage')
    PercentDMSO = settings.HybridizationBuffer_DMSO_Percentage;
else
    PercentDMSO = NoFieldDefaultParameterValue('HybridizationBuffer_DMSO_Percentage');
end

if isfield(settings,'ReferenceTemperatureCelsius')
    ReferenceTemperatureCelsius = settings.ReferenceTemperatureCelsius;
else
    ReferenceTemperatureCelsius = 37;
end


%% Handle Functions
if ~(ismcc || isdeployed)
    %#exclude heaviside
    H2_func = @(z,x) heaviside(z-x');
else
    H2_func = @(z,x) deployable_heaviside(z-x');
end
plus_Random = @(x,y) conv(x,y)/sum(conv(x,y));
minus_Random = @(x,y) conv(x,flip(y),'same')/sum(conv(x,flip(y),'same'));
pIntensity = @(Istep,Mu,Std) pdf('Normal',Istep,Mu,Std)/sum(pdf('Normal',Istep,Mu,Std));
nProbeIntensity = @(Istep,Mu,Std,Nr,x) pdf('Normal',Istep,Mu/Nr*x,Std/Nr*x)/sum(pdf('Normal',Istep,Mu/Nr*x,Std/Nr*x));
V_Cell = @(R) 4/3*pi*(R^3)/10^15;%um to L
z_domain_function = @(z,Pz) z(Pz>0);
Pz_domain_function = @(Pz) Pz(Pz>0)/sum(Pz(Pz>0));

Rpx_spot = 5;Dcell = 150;%px  N Probes*area_spot/area_cell =
c = 1;m = 4;d = 1;t = 1;
Rcell = 10;%um to L
maxProbes = 96;
errThreshold = 1;
MaxIter = 40;
GuessConc = 10^-10;
PC0 = 5/10^6;%5uM
Tref = 37+273.15;
Mvec = [4 8];
UreaConc_OligostanHT = 7.5;
FormamideConc_PaintSHOP = 50;
FormamideConc_MERFISH = 30;
FormamideConc_Stellaris = 10;
NA_OneMolarWithoutAccountingForSodium = 0.15;
NA_OneMolarWithAccountingForSodium = 0.195;
NA_basis = NA_OneMolarWithAccountingForSodium;

%DNAT original (37, 37, 48, 37, 42), (0 0 7.5 0 0), (0 10% 0 50% 30%), (2x, 2x 1x 2x 2x)
ConditionVector_Temperature = [37 37 48 42 37]+273.15;
ConditionVector_Urea = [0 0 UreaConc_OligostanHT 0 0]; 
ConditionVector_Formamide = [0 FormamideConc_Stellaris 0 FormamideConc_PaintSHOP FormamideConc_MERFISH];
ConditionVector_Salt = NA_basis*[2 2 1 2 2];

Dvec = 1;%1/10^6 is the point where it drops
Hvec = [0 1];

Nstacks = 67;

settings.PrimerConcentration = PC0;

UseSingleCellSize = 1;
UseDataCellSize = 0;
cellType = 2;nStackPicked = 3;
Rspot = 5;
Mean_Diameter0 = 150;
STD_Diameter0 = 0.4;
Diameter_indx = 1:1000;
HybridizationTemperature = 37;
ProbeSpacing_ForMaxProbeCalculation = 0;


SI = 0:0.1:3000;%only works if SI
SI_SignalMinusBackgd_I = -max(SI):0.1:1*max(SI);
SI_Signal_wAuto_I = 0:0.1:2*max(SI);

NumReferenceProbes = 48;
PROBE = 'CY5';
Match_Probe = find(arrayfun(@(x) strcmp(strtrim(RefImageSpecs.PROBE(x,:)),PROBE), 1:size(RefImageSpecs.PROBE,1)));
CellBackgd_Mean = RefImageSpecs.CELLBKG_MEAN(Match_Probe);
CellBackgd_STD = RefImageSpecs.CELLBKG_STD(Match_Probe);
AutoBackground_Mean = mean(CellBackgd_Mean(~isnan(CellBackgd_Mean)));
AutoBackground_STD = mean(CellBackgd_STD(~isnan(CellBackgd_STD)));
Pr_Auto_I = pIntensity(SI,AutoBackground_Mean,AutoBackground_STD);%I over SI
Signal_Median = RefImageSpecs.SIGNAL_MEDIAN(Match_Probe);
SpotIntensity_Mean = mean(Signal_Median(~isnan(Signal_Median)));
%SignalMinusBackgd_Median = Signal_Median - CellBackgd_Mean;
%SpotIntensity_Mean = mean(SignalMinusBackgd_Median(~isnan(SignalMinusBackgd_Median)));
SpotIntensity_STD = sqrt(SpotIntensity_Mean);
IntensityPerProbe_Mean = SpotIntensity_Mean/NumReferenceProbes;
IntensityPerProbe_STD = SpotIntensity_STD/NumReferenceProbes;
if (~UseDataCellSize)
    Pr_NP0 = pdf('Normal',Diameter_indx,Mean_Diameter0,STD_Diameter0);
    Mean_Diameter= Mean_Diameter0;
    STD_Diameter = STD_Diameter0;
    clear Mean_Diameter0 STD_Diameter0
else
    Cell_Options = unique(RefImageSpecs2.CELLTYPE,'rows');
    Nstack_Options = unique(RefImageSpecs2.USED_Z);
    organismName = Cell_Options(cellType,:);
    Nstacks = Nstack_Options(nStackPicked);
    Match2_Probe = find(arrayfun(@(x) strcmp(strtrim(RefImageSpecs2.PROBE(x,:)),PROBE), 1:size(RefImageSpecs2.PROBE,1)));
    Match2_cellType = find(arrayfun(@(x) strcmp(strtrim(RefImageSpecs2.CELLTYPE(x,:)),strtrim(organismName)), 1:size(RefImageSpecs2.PROBE,1)));
    Match2_NumStacks = find(RefImageSpecs2.USED_Z==Nstacks);
    Match2_cases = intersect(intersect(Match2_Probe,Match2_cellType),Match2_NumStacks);
    ReferenceCellsPxDia = 2*sqrt(RefImageSpecs2.CELL_CROSSSEC_AREA_PX(Match2_cases)/pi);
    PxDia_pd = fitdist(ReferenceCellsPxDia,'Normal');
    Mean_Diameter = PxDia_pd.mu;
    STD_Diameter = PxDia_pd.sigma;
    clear organismName Match2_Probe Match2_cellType Match2_NumStacks Match2_cases ReferenceCellsPxDia NstacK_Options Cell_Options PxDia_pd
end
if (UseSingleCellSize)
    Pr_NP = 1;
    Diameter_vals = Mean_Diameter;
else
    Pr_NP0 = pdf('Normal',Diameter_indx,Mean_Diameter,STD_Diameter);
    Qr_NP0 = cumsum(Pr_NP0)/sum(Pr_NP0);
    idx_Dia = find(double(Qr_NP0>=0.5*delta).*double(Qr_NP0<=1-0.5*delta)==1);
    Diameter_vals = Diameter_indx(idx_Dia);
    Pr_NP = Pr_NP0(idx_Dia)/sum(Pr_NP0(idx_Dia));
    clear idx_Dia Qr_NP0 Pr_NP0 Diameter_indx
end



%nExpressionMatrix = ndSparse(ExpressionMatrix_nTPM/(V_Cell(Rcell)*6.022*10^23));


if (ndims(dHeq_Complement)~=3)%error quick fix
    dHeq_Complement =  permute(repmat(dHeq_Complement, [1 1 size(dHeq_mod,3)]),[1 3 2]);
    dSeq_Complement = permute(repmat(dSeq_Complement, [1 1 size(dHeq_mod,3)]),[1 3 2]);
    dCp_Complement = permute(repmat(dCp_Complement, [1 1 size(dHeq_mod,3)]),[1 3 2]);
    Nbp_Complement = permute(repmat(Nbp_Complement, [1 1 size(Nbp_mod,3)]),[1 3 2]);
    GCFraction_Complement = permute(repmat(GCFraction_Complement, [1 1 size(GCFraction_mod,3)]),[1 3 2]);
end
fprintf("Computing Probe Design Target Packing Efficiency")
fprintf('\n')
fprintf('\n')
LocMax = max(cell2mat(cellfun(@(x) x,probes(:,3),'UniformOutput',false)));
Lpmin = min(cell2mat(cellfun(@length,probes(:,2),'UniformOutput',false)));
TargetLength = LocMax + Lpmin - 1;
theoryMaxProbes = floor(TargetLength/(Lpmin+settings.ProbeSpacing));
if (theoryMaxProbes>settings.maxProbes)
    theoryMaxProbes = settings.maxProbes;
end
PackEf = length(Pset)/theoryMaxProbes;
ModelMetrics.PackingEfficiency = PackEf;
fprintf("Generating thermodynamic-kinetic model structure")
fprintf('\n')
fprintf('\n')
[Ns_Config,Nc_Config,Js_RNA,Js_DNA,Js_Sites,solvr]  = ...
    A_ModelSolverWrapper_V5(probes,Pset,settings,DoesProbeBindSite,DNA_IDs,NonDNA_IDs,dCp_mod,dHeq_mod,dSeq_mod,Nbp_mod,GCFraction_mod,dCp_Complement,dSeq_Complement,dHeq_Complement,Nbp_Complement,GCFraction_Complement);


conditions = solvr.conditions;
linearIndexed = solvr.ModelSolverFunctions_linIndex;
MultiDim_PJSMC = solvr.ModelSolverFunctions_5D;
MultiDim_PJSMTDC = solvr.ModelSolverFunctions_7D;
ExpressionMatrix_nTPM(:,setdiff(1:size(ExpressionMatrix_nTPM,2),Cvec)) = 0;
ExpressionInterMediate = sparse(ExpressionMatrix_nTPM)/(V_Cell(Rcell)*6.022*10^23);
ExpressionInterMediate(setdiff(1:size(ExpressionMatrix_nTPM,1),Js_RNA(Pset))',:) = 0;
ExpressionInterMediate(isnan(ExpressionInterMediate)) = 0;
nExpressionMatrix= reshape(ndSparse(ExpressionInterMediate),size(ExpressionMatrix_nTPM));
clear ExpressionInterMediate ExpressionMatrix_nTPM
ProbeSetMetrics.Ns_Config = Ns_Config;
ProbeSetMetrics.Nc_Config = Nc_Config;
ProbeSetMetrics.Js_RNA = Js_RNA;
ProbeSetMetrics.Js_DNA = Js_DNA;
ProbeSetMetrics.Js_Sites = Js_Sites;
ProbeSetMetrics.ModelSolverFunctions_7D = solvr.ModelSolverFunctions_7D;
ProbeSetMetrics.ModelSolverFunctions_5D = solvr.ModelSolverFunctions_5D;
ProbeSetMetrics.ModelSolverFunctions_linIndex = solvr.ModelSolverFunctions_linIndex;
ProbeSetMetrics.conditions = conditions;
ModelSolverFunctions = solvr.ModelSolverFunctions_linIndex;

Tvec = ConditionVector_Temperature;
[~,m_unique_loc,~] = unique(Mvec);
% [~,t_unique_loc,~] = unique(Tvec);
t_unique_loc = 1:length(ConditionVector_Temperature);
[~,d_unique_loc,~] = unique(Dvec);

ProbeSetMetrics.SolutionModels = Mvec(m_unique_loc);
ProbeSetMetrics.SolutionTemperatures = Tvec(t_unique_loc);
ProbeSetMetrics.SolutionDilutions = Dvec(d_unique_loc);
%ProbeSetMetrics.SolutionHeatCapacity = Dvec(d_unique_loc);


ProbeSetMetrics.SolutionCellLines = Cvec;
ProbeSetMetrics.iter = zeros(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.err = zeros(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc),length(Cvec));
ProbeSetMetrics.varSSE = zeros(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc),length(Cvec));
ProbeSetMetrics.eqSSE = zeros(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc),length(Cvec));
ProbeSetMetrics.BindingPredictions.CProbes_Free = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.p_IndividualTargets_nBound_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.c_IndividualTargets_nBound_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.p_TargetSites_Bound_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.c_TargetSites_Bound_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.c_OnOtherOff_nBound_ModelTemperatureDilutionVector =  cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Con_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Coff_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Cother_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Pon_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Poff_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Pother_Distribution_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Non_Count_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Noff_Count_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Nother_Count_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Non_history_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Nother_history_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Noff_history_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.Noff_tot_history_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.IsoIgnorantConfusion_Probe_P_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.IsoSpecificConfusion_Probe_P_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.BindingPredictions.IsoAgnosticConfusion_Probe_P_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Ioff_history_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Pr_Non_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Pr_Nother_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Pr_Noff_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Non_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Nother_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.Noff_I_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.QzSignal_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.PzSignal_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.QzCellBkg_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.PzCellBkg_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.QzSignalMinusBackgd_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.IntensityPredictions.PzSignalMinusBackgd_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoIgnorant_SpotCountMetrics_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoSpecific_SpotCountMetrics_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoAgnostic_SpotCountMetrics_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoIgnorant_wAuto_SpotCounts_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoSpecific_wAuto_SpotCounts_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
ProbeSetMetrics.CountPredictions.IsoAgnostic_wAuto_SpotCounts_ModelTemperatureDilutionVector = cell(length(m_unique_loc),length(t_unique_loc),length(d_unique_loc));
fprintf("Solving model for all specified solution configurations")
fprintf('\n')
fprintf('\n')


if isfield(settings,'HybridizationBuffer_FormamideMethod')
    FormamideMethod = settings.HybridizationBuffer_FormamideMethod;
else
    FormamideMethod = NoFieldDefaultParameterValue('HybridizationBuffer_FormamideMethod');
end
if isfield(settings,'HybridizationBuffer_Urea_Molarity')
    UreaConc = settings.HybridizationBuffer_Urea_Molarity;
else
    UreaConc = NoFieldDefaultParameterValue('HybridizationBuffer_Urea_Molarity');
end
if isfield(settings,'HybridizationBuffer_Formamide_Molarity')
    FormamideConc = settings.HybridizationBuffer_Formamide_Molarity;
else
    FormamideConc = NoFieldDefaultParameterValue('HybridizationBuffer_Formamide_Molarity');
end
if isfield(settings,'HybridizationBuffer_Formamide_Percentage')
    PercentFormamide = settings.HybridizationBuffer_Formamide_Percentage;
else
    PercentFormamide = NoFieldDefaultParameterValue('HybridizationBuffer_Formamide_Percentage');
end
if isfield(settings,'HybridizationBuffer_DMSO_Percentage')
    PercentDMSO = settings.HybridizationBuffer_DMSO_Percentage;
else
    PercentDMSO = NoFieldDefaultParameterValue('HybridizationBuffer_DMSO_Percentage');
end



for m_unique_loci = 1:length(m_unique_loc)
    for t_unique_loci = 1:length(t_unique_loc)
        for d_unique_loci = 1:length(d_unique_loc)

            conditions.UseHeatCapacity = true;

            if (t_unique_loci==1)
                conditions.Salt = conditions.SaltRef_eq(Mvec(m_unique_loc(m_unique_loci)));
                UreaConc = 0;
                PercentFormamide = 0;
            else
                conditions.Salt = ConditionVector_Salt(t_unique_loci);
                UreaConc = ConditionVector_Urea(t_unique_loci);
                PercentFormamide = ConditionVector_Formamide(t_unique_loci);
            end
            switch FormamideMethod
                case 1
                    Dnat = k_DMSO*PercentDMSO+k_Urea*UreaConc+k_FormamidePct*PercentFormamide;
                case 2
                    Dnat = k_DMSO*PercentDMSO+k_Urea*UreaConc+k_Formamide_M(GCFraction)*FormamideConc;
            end
            CProbes_Free = GuessConc*ones(length(Pset),length(Mvec(m_unique_loc(m_unique_loci))),length(Cvec));
            CProbes_Free0 = GuessConc*ones(length(Pset),length(Mvec(m_unique_loc(m_unique_loci))),length(Cvec));
            ProbeConc = PC0*squeeze(permute(repmat(Dvec(d_unique_loc(d_unique_loci)),[1 1 length(Pset) 1 1 length(Cvec)]),[1 3 4 5 2 6]));
            fprintf("Solving model for free-steady state probe concentrations")
            fprintf('\n')
            fprintf(strcat("Initial Probe Concentration = ",string(PC0*Dvec(d_unique_loc(d_unique_loci))),"μM, Gibbs Model = ",string(Mvec(m_unique_loc(m_unique_loci))),",Temperature = ",string(Tvec(t_unique_loc(t_unique_loci))-273.15),"°C"))
            fprintf('\n')
            fprintf('\n')
            [CProbes_Free,varSSE,err,iter,eqSSE] = A_ModelEquilibriumSolverWrapper_V5(ModelSolverFunctions,MaxIter,errThreshold,Pset,nExpressionMatrix,Tvec(t_unique_loc(t_unique_loci)),Mvec(m_unique_loc(m_unique_loci)),Dvec(d_unique_loc(d_unique_loci)),Cvec,Tref,Ns_Config,Nc_Config,CProbes_Free0,CProbes_Free,ProbeConc,Js_RNA,Js_DNA,Js_Sites,Dnat,conditions,0);
            ProbeSetMetrics.iter(m_unique_loci,t_unique_loci,d_unique_loci)  = iter;
            ProbeSetMetrics.err(m_unique_loci,t_unique_loci,d_unique_loci,1:length(Cvec)) = err;
            %ProbeSetMetrics.varSSE(m_unique_loci,t_unique_loci,d_unique_loci,1:length(Cvec))  = varSSE;
            %ProbeSetMetrics.eqSSE(m_unique_loci,t_unique_loci,d_unique_loci,1:length(Cvec))  = eqSSE;
            ProbeSetMetrics.CProbes_Free{m_unique_loci,t_unique_loci,d_unique_loci} = CProbes_Free;
            fprintf("Computing model steady-state equilibrium probe-target duplex concentrations")
            fprintf('\n')
            fprintf(strcat("Initial Probe Concentration = ",string(PC0*Dvec(d_unique_loc(d_unique_loci))),"μM, Gibbs Model = ",string(Mvec(m_unique_loc(m_unique_loci))),",Temperature = ",string(Tvec(t_unique_loc(t_unique_loci))-273.15),"°C"))
            fprintf('\n')
            fprintf('\n')
            if (nnz(dHeq_mod(:,:,:,m_unique_loc(m_unique_loci)))+nnz(dSeq_mod(:,:,:,m_unique_loc(m_unique_loci)))>0)
                [c_Target_nBound,p_TargetSites_Bound,c_TargetSites_Bound,c_IndividualTargets_nBound,p_IndividualTargets_nBound,tHit] = ...
                    A_DetectionSolverWrapper_V5(ModelSolverFunctions,...
                    [1 1 1],Pset,settings,nExpressionMatrix,Tvec(t_unique_loc(t_unique_loci)),Mvec(m_unique_loc(m_unique_loci)),Dvec(d_unique_loc(d_unique_loci)),Cvec,Tref,CProbes_Free,DoesProbeBindSite,Js_RNA,Js_DNA,Js_Sites,Names,ON_IDs_specific,ON_IDs_agnostic,OFF_IDs,Dnat,conditions);
                ProbeSetMetrics.BindingPredictions.p_IndividualTargets_nBound_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_IndividualTargets_nBound;   %same regardless of t has all t, currently just adds to memory, by duplication
                ProbeSetMetrics.BindingPredictions.c_IndividualTargets_nBound_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = c_IndividualTargets_nBound;    %same regardless of t has all t, currently just adds to memory, by duplication
                ProbeSetMetrics.BindingPredictions.p_TargetSites_Bound_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_TargetSites_Bound;   %same regardless of t has all t, currently just adds to memory, by duplication
                ProbeSetMetrics.BindingPredictions.c_TargetSites_Bound_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = c_TargetSites_Bound;    %same regardless of t has all t, currently just adds to memory, by duplication
                ProbeSetMetrics.BindingPredictions.c_OnOtherOff_nBound_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = c_Target_nBound;
                pON_IDs = ismember(tHit,ON_IDs_specific);
                pOFF_IDs = ismember(tHit,OFF_IDs);
                pON_IDs_other = ismember(tHit,setdiff(ON_IDs_agnostic,ON_IDs_specific));
                if (~isempty(find(pON_IDs_other)))
                    p_Isoforms_1D = p_IndividualTargets_nBound([find(pON_IDs); find(pON_IDs_other)],:,:);
                    p_Isoform_Identifiability_P = CATnWrapper(arrayfun(@(c) arrayfun(@(x,y) 1/2*sum(abs(p_Isoforms_1D(x,:,c)-p_Isoforms_1D(y,:,c)),'all'), ...
                        meshgrid(1: length(ON_IDs_agnostic),1:length(ON_IDs_agnostic)),...
                        meshgrid(1:length(ON_IDs_agnostic),1:length(ON_IDs_agnostic))'),1:length(Cvec),'UniformOutput',0),3);
                    ProbeSetMetrics.BindingPredictions.p_Isoforms_P_1D_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_Isoforms_1D;
                    ProbeSetMetrics.BindingPredictions.p_Isoform_Identifiability_P_1D_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_Isoform_Identifiability_P;
                else
                    ProbeSetMetrics.BindingPredictions.p_Isoforms_P_1D_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.p_Isoform_Identifiability_P_1D_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                end
                if (N_Fluorophores>1&&length(Pset)>1)
                    tilePosition = cell2mat(probes(Pset,3));
                    [~,probe_individual_binding_tile_order] = sort(tilePosition,'ascend');
                    PsetTilePositionOrder = 1:length(Pset);
                    % Get even-valued entries or odd
                    Fluorophore_labeled_probes = cell(1,N_Fluorophores);
                    pAnyBindSiteCM0_Fluorophores = cell(1,N_Fluorophores);
                    for nflo = 1:N_Fluorophores
                        Fluorophore_labeled_probes{nflo} = probe_individual_binding_tile_order(PsetTilePositionOrder(mod(PsetTilePositionOrder, N_Fluorophores) == nflo-1));
                    end
                    %subset of targets to actually binded
                    %P,T,S,M, .....
                    Js = @(x) find(sum(squeeze(sum(DoesProbeBindSite(x,:,:),1)),2)>0);
                    Sx = unique(cell2mat(arrayfun(@(x) find(sum(DoesProbeBindSite(Pset,x,:),1)>0)',Js(Pset),'Un',0)));
                    %different for multi-weave and split or probes having any number of labels
                    switch ModelSolverFunctions.solverType
                        case 0
                            if (length(Pset)>1)
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(sum(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,:),1));
                                end
                            else
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,:));
                                end
                            end
                        case 1
                            if (length(Pset)>1)
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(sum(squeeze(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,:)),1));
                                end
                            else
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,:));
                                end
                            end
                        case 2
                            if (length(Pset)>1)
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(sum(squeeze(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,1,1,:)),1));
                                end
                            else
                                for nflo = 1:N_Fluorophores
                                    pAnyBindSiteCM0_Fluorophores{nflo} = squeeze(p_TargetSites_Bound(Fluorophore_labeled_probes{nflo},:,Sx,1,1,1,:));
                                end
                            end
                    end
                    tHit = unique(cell2mat(arrayfun(@(nflo) reshape(find(squeeze(sum(sum(pAnyBindSiteCM0_Fluorophores{nflo},2),3))>0),1,[]),1:N_Fluorophores,'Un',0)));
                    pON_IDs = ismember(tHit,ON_IDs_specific);
                    pOFF_IDs = ismember(tHit,OFF_IDs);
                    pON_IDs_other = ismember(tHit,setdiff(ON_IDs_agnostic,ON_IDs_specific));
                    p_multi_single_labeled_Fluorophores = permute(CATnWrapper(pAnyBindSiteCM0_Fluorophores,4),[2 4 1 3]);
                    if computeMultiFluorophoreLabelingStatistics
                    p_multi_nBound = F_DiscretePoissonMultinomialMultiAny_V3(p_multi_single_labeled_Fluorophores(:,:,tHit,:),'LS');
                    if (~isempty(find(pON_IDs_other)))
                        front_indices = repmat({':'}, 1, N_Fluorophores);
                        handle_ab = @(a,b) [{a},front_indices, {b}];
                        handle_slice_indexing = @(A) A{:};
                        dimAgnosticON_IDs_indices = [find(pON_IDs) find(pON_IDs_other)];
                        end_indices = repmat({':'}, 1, 1);
                        all_indices_AgnosticON_IDs = [front_indices, {dimAgnosticON_IDs_indices},end_indices];
                        p_Isoforms_ND = permute(p_multi_nBound(all_indices_AgnosticON_IDs{:}),[N_Fluorophores+1 1:N_Fluorophores N_Fluorophores+2]);
                        p_Isoform_Identifiability_ND_P = CATnWrapper(arrayfun(@(c) arrayfun(@(x,y) 1/2*sum(squeeze(abs(p_Isoforms_ND(handle_slice_indexing(handle_ab(x,c)))-p_Isoforms_ND(handle_slice_indexing(handle_ab(y,c))))),'all'), ...
                            meshgrid(1: length(ON_IDs_agnostic),1:length(ON_IDs_agnostic)),...
                            meshgrid(1:length(ON_IDs_agnostic),1: length(ON_IDs_agnostic))'),1:length(Cvec),'UniformOutput',0),N_Fluorophores+1);
                        ProbeSetMetrics.BindingPredictions.p_Isoforms_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_Isoforms_ND;
                        ProbeSetMetrics.BindingPredictions.p_Isoform_Identifiability_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_Isoform_Identifiability_ND_P;
                    else
                        ProbeSetMetrics.BindingPredictions.p_Isoforms_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                        ProbeSetMetrics.BindingPredictions.p_Isoform_Identifiability_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    end
                    multi_dims = size(p_multi_nBound);
                    Nt_multi_nBound = repmat(reshape(nExpressionMatrix(tHit,Cvec),[1 1 length(tHit) length(Cvec)]),[multi_dims(1:N_Fluorophores) 1 1]).*p_multi_nBound;
                    front_indices = repmat({':'}, 1, N_Fluorophores);
                    dimON_IDs_indices = find(pON_IDs);
                    dimON_IDs_other_indices = find(pON_IDs_other);
                    dimOFF_IDs_indices = find(pOFF_IDs);
                    end_indices = repmat({':'}, 1, 1);
                    all_indices_pON_IDs = [front_indices, {dimON_IDs_indices},end_indices];
                    all_indices_pON_IDs_other = [front_indices, {dimON_IDs_other_indices},end_indices];
                    all_indices_pOFF_IDs = [front_indices, {dimOFF_IDs_indices},end_indices];
                    NtON_multi_specific = squeeze(sum(Nt_multi_nBound(all_indices_pON_IDs{:}),N_Fluorophores+1,'omitnan'));
                    NtON_multi_other = squeeze(sum(Nt_multi_nBound(all_indices_pON_IDs_other{:}),N_Fluorophores+1,'omitnan'));
                    NtOFF_multi = squeeze(sum(Nt_multi_nBound(all_indices_pOFF_IDs{:}),N_Fluorophores+1,'omitnan'));
                    NtN_multi = permute(CATnWrapper({NtON_multi_specific,NtON_multi_other,NtOFF_multi},N_Fluorophores+2),[N_Fluorophores+2 1:N_Fluorophores+1]);
                    NtTotal_multi = squeeze(sum(NtN_multi,1));
                    ProbeSetMetrics.BindingPredictions.p_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = p_multi_nBound;
                    ProbeSetMetrics.BindingPredictions.c_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Nt_multi_nBound;    %same regardless of t has all t, currently just adds to memory, by duplication
                    ProbeSetMetrics.BindingPredictions.c_OnOtherOff_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = NtN_multi;
                    ProbeSetMetrics.BindingPredictions.c_Total_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = NtTotal_multi;
                    else
                    ProbeSetMetrics.BindingPredictions.p_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_OnOtherOff_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_Total_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    end
                    if computeMultiFluorophoreLabelingStatistics && computeMultiFluorophoreLabelingPMFstatistics
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Ind_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(p_multi_nBound, [1:N_Fluorophores], [], [], [], N_Fluorophores + [1 2], [], [],[]);
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Total_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(NtTotal_multi , [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_ON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(NtON_multi_specific, [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} =  F_PMF_generalMetrics(NtOFF_multi, [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                    if ~isempty(find(pON_IDs_other, 1))
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OTHER_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(NtON_multi_other, [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_AgnosticON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(NtON_multi_other+NtOFF_multi, [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_SpecificOFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = F_PMF_generalMetrics(NtON_multi_other+NtON_multi_specific, [1:N_Fluorophores], N_Fluorophores + [1], [], [], [], [], [],[]);
                    else
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OTHER_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_AgnosticON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                        ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_SpecificOFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    end
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Ind_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Total_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}  = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_ON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}  = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OTHER_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_AgnosticON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_SpecificOFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];         
                    end
                else
                    ProbeSetMetrics.BindingPredictions.p_Isoforms_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.p_Isoform_Identifiability_P_ND_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.p_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_IndividualTargets_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_OnOtherOff_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.c_Total_nBoundMulti_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Ind_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_Total_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}  = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_ON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}  = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_OTHER_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_AgnosticON_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                    ProbeSetMetrics.BindingPredictions.MultiFluoroMetrics_P_SpecificOFF_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                end
                %Probe Binding Calculations
                fprintf("Computing probe set on/off-target binding model metrics")
                fprintf('\n')
                fprintf(strcat("Initial Probe Concentration = ",string(PC0*Dvec(d_unique_loc(d_unique_loci))),"μM, Gibbs Model = ",string(Mvec(m_unique_loc(m_unique_loci))),",Temperature = ",string(Tvec(t_unique_loc(t_unique_loci))-273.15),"°C"))
                fprintf('\n')
                fprintf(strcat("Cell Radius = ",string(Rcell),"μm"))
                fprintf('\n')
                fprintf('\n')
                % if (settings.BLASTdna)
                %     DNA_IDs = find(ismember(Names,settings.DNAdbParser));%IDs
                % else
                %     DNA_IDs = [];
                % end
                % if (settings.BLASTrna)
                %     NonDNA_IDs = find(ismember(Names,settings.RNAdbParser));%IDs
                % else
                %     NonDNA_IDs =[];
                % end
                OnSpecificCounts = squeeze(c_Target_nBound(1,:,:));
                OnOtherCounts = squeeze(c_Target_nBound(2,:,:));
                OffCounts = squeeze(c_Target_nBound(3,:,:));
                OnSpecificDistribution = OnSpecificCounts./sum(OnSpecificCounts,1,'omitnan');
                OnOtherDistribution = OnOtherCounts./sum(OnOtherCounts,1,'omitnan');
                OffDistribution = OffCounts./sum(OffCounts,1,'omitnan');
                Non_Counts = sum(OnSpecificCounts,'omitnan')*(V_Cell(Rcell)*6.022*10^23);
                Nother_Counts= sum(OnOtherCounts,'omitnan')*(V_Cell(Rcell)*6.022*10^23);
                Noff_Counts = sum(OffCounts,'omitnan')*(V_Cell(Rcell)*6.022*10^23);
                Non_P = Non_Counts.*OnSpecificDistribution;
                Nother_P = Nother_Counts.*OnOtherDistribution;
                Noff_P = Noff_Counts.*OffDistribution;
                Non_P(isnan(Non_P)) = 0;
                Noff_P(isnan(Noff_P)) = 0;
                Nother_P(isnan(Nother_P)) = 0;
                Non_P = Non_P(1:find(squeeze(sum(Non_P,2))>0, 1, 'last'),:);
                Nother_P = Nother_P(1:find(squeeze(sum(Nother_P,2))>0, 1, 'last'),:);
                Noff_P = Noff_P(1:find(squeeze(sum(Noff_P,2))>0, 1, 'last'),:);
                output_exists = 1;
                if (isempty(Non_P))
                    Non_P = ndSparse.build([max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)]) length(Cvec)],0);
                end
                if (isempty(Nother_P))
                    Nother_P = ndSparse.build([max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)]) length(Cvec)],0);
                end
                if (isempty(Noff_P))
                    Noff_P = ndSparse.build([max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])  length(Cvec)],0);
                end


                if (output_exists)
                    Basic_Noff = sum(Noff_P.*(0:size(Noff_P,1)-1)',1);
                    ProbeSetMetrics.BindingPredictions.Con_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = OnSpecificCounts;
                    ProbeSetMetrics.BindingPredictions.Cother_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = OnOtherCounts;
                    ProbeSetMetrics.BindingPredictions.Coff_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}= OffCounts;
                    ProbeSetMetrics.BindingPredictions.Pon_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = OnSpecificDistribution;
                    ProbeSetMetrics.BindingPredictions.Pother_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = OnOtherDistribution;
                    ProbeSetMetrics.BindingPredictions.Poff_Distribution_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = OffDistribution;
                    ProbeSetMetrics.BindingPredictions.Non_Count_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Non_Counts;
                    ProbeSetMetrics.BindingPredictions.Nother_Count_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Nother_Counts;
                    ProbeSetMetrics.BindingPredictions.Noff_Count_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Noff_Counts;
                    ProbeSetMetrics.BindingPredictions.Non_history_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Non_P;
                    ProbeSetMetrics.BindingPredictions.Nother_history_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci}= Nother_P;
                    ProbeSetMetrics.BindingPredictions.Noff_history_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Noff_P;
                    ProbeSetMetrics.BindingPredictions.Noff_tot_history_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Basic_Noff;
                    if computeConfusionStatistics
                        IsoIgnorantConfusion_P = confusionMatrixWrapper_MultiCell(...
                            CATnWrapper({permute(Non_P(2:end,:),[2 1]), ndSparse.build([size(Non_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Non_P,1)])},2),...
                            CATnWrapper({permute(Noff_P(2:end,:),[2 1]), ndSparse.build([size(Noff_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Noff_P,1)])},2));
                        if (~isempty(Nother_P))
                            IsoSpecificConfusion_P = confusionMatrixWrapper_MultiCell(...
                                CATnWrapper({permute(Non_P(2:end,:),[2 1]), ndSparse.build([size(Non_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Non_P,1)])},2),...
                                CATnWrapper({permute(Noff_P(2:end,:),[2 1]), ndSparse.build([size(Noff_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Noff_P,1)])},2)+...
                                CATnWrapper({permute(Nother_P(2:end,:),[2 1]), ndSparse.build([size(Nother_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Nother_P,1)])},2));
                            IsoAgnosticConfusion_P = confusionMatrixWrapper_MultiCell(...
                                CATnWrapper({permute(Non_P(2:end,:),[2 1]), ndSparse.build([size(Non_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Non_P,1)])},2)+...
                                CATnWrapper({permute(Nother_P(2:end,:),[2 1]), ndSparse.build([size(Nother_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Nother_P,1)])},2),...
                                CATnWrapper({permute(Noff_P(2:end,:),[2 1]), ndSparse.build([size(Noff_P,2) max([size(Non_P,1) size(Noff_P,1) size(Nother_P,1)])-size(Noff_P,1)])},2));
                        else
                            IsoSpecificConfusion_P = [];
                            IsoAgnosticConfusion_P = [];
                        end
                        ProbeSetMetrics.BindingPredictions.IsoIgnorantConfusion_Probe_P_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoIgnorantConfusion_P;
                        ProbeSetMetrics.BindingPredictions.IsoSpecificConfusion_Probe_P_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoSpecificConfusion_P;
                        ProbeSetMetrics.BindingPredictions.IsoAgnosticConfusion_Probe_P_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoAgnosticConfusion_P;
                    end
                    fprintf("Computing predicted probe set spot intensity and spot detection model metrics")
                    fprintf('\n')
                    fprintf(strcat("Initial Probe Concentration = ",string(PC0*Dvec(d_unique_loc(d_unique_loci))),"μM, Gibbs Model = ",string(Mvec(m_unique_loc(m_unique_loci))),",Temperature = ",string(Tvec(t_unique_loc(t_unique_loci))-273.15),"°C"))
                    fprintf('\n')
                    fprintf(strcat("Reference Mean Autofluorescence Background Intensity = ",string(AutoBackground_Mean)," ","a.u."))
                    fprintf('\n')
                    fprintf(strcat("Reference Autofluorescence Background Intensity Standard Deviation = ",string(AutoBackground_STD)))
                    fprintf('\n')
                    fprintf(strcat("Reference Mean Single Probe Intensity = ",string(IntensityPerProbe_Mean)," ","a.u."))
                    fprintf('\n')
                    fprintf(strcat("Reference Single Probe Intensity Standard Deviation = ",string(IntensityPerProbe_STD)))
                    fprintf('\n')
                    fprintf(strcat("Cell Pixel Diameter = ",string(Mean_Diameter),"px"))
                    fprintf('\n')
                    fprintf(strcat("Spot Radius = ",string(Rspot),"px"))
                    fprintf('\n')
                    fprintf('\n')
                    %% Itensity with Cell Size Calculations
                    if computeIntensityStatistics
                        %Intensity Calculations
                        Ioff_Pixel = repmat(Basic_Noff,[length(Diameter_vals) 1])*IntensityPerProbe_Mean/Nstacks*Rspot^2./(pi/4*Diameter_vals'.^2);%for all diameter entries
                        Pn_XtoI_ON =  [CATnWrapper(arrayfun(@(x) nProbeIntensity(SI,SpotIntensity_Mean,SpotIntensity_STD,NumReferenceProbes,x),1:size(Non_P,1)-1,'Un',0),1)];
                        Pn_XtoI_OTHER =  [CATnWrapper(arrayfun(@(x) nProbeIntensity(SI,SpotIntensity_Mean,SpotIntensity_STD,NumReferenceProbes,x),1:size(Nother_P,1)-1,'Un',0),1)];
                        Pn_XtoI_OFF =  [CATnWrapper(arrayfun(@(x) nProbeIntensity(SI,SpotIntensity_Mean,SpotIntensity_STD,NumReferenceProbes,x),1:size(Noff_P,1)-1,'Un',0),1)];
                        Pon_I = permute(squeeze(sum(permute(repmat(Non_P(2:end,:)',[1 1 length(SI)]),[2 3 1]).*Pn_XtoI_ON,1))./sum(Non_P(2:end,:),1),[2 1]);%I over SI
                        Pon_I(isnan(Pon_I)) = 0;
                        if (sum(ismember(sum(Non_P,1),0))>0)
                            Pon_I(sum(Non_P,1)==0,1) = 1;
                        end
                        Non_I = sum(Non_P(2:end,:),1)'.*Pon_I;
                        if (~isempty(Nother_P))
                            Pother_I = permute(squeeze(sum(permute(repmat(Nother_P(2:end,:)',[1 1 length(SI)]),[2 3 1]).*Pn_XtoI_OTHER,1))./sum(Nother_P(2:end,:),1),[2 1]);%I over SI
                            Pother_I(isnan(Pother_I)) = 0;
                            if (sum(ismember(sum(Nother_P,1),0))>0)
                                Pother_I(sum(Nother_P,1)==0,1) = 1;
                            end
                            Nother_I = sum(Nother_P(2:end,:),1)'.*Pother_I;
                        else
                            Pother_I = [];
                            Nother_I = [];
                        end
                        Poff_I = permute(squeeze(sum(permute(repmat(Noff_P(2:end,:)',[1 1 length(SI)]),[2 3 1]).*Pn_XtoI_OFF,1))./sum(Noff_P(2:end,:),1),[2 1]);%I over SI
                        Poff_I(isnan(Poff_I)) = 0;
                        if (sum(ismember(sum(Noff_P,1),0))>0)
                            Poff_I(sum(Noff_P,1)==0,1) = 1;
                        end
                        Noff_I = sum(Noff_P(2:end,:),1)'.*Poff_I;
                        Pon_wAuto_I = CATnWrapper(arrayfun(@(x) plus_Random(full(squeeze(Pon_I(x,:))),Pr_Auto_I),1:size(Pon_I,1),'Un',0),1);
                        if (~isempty(Nother_P))
                            Pother_wAuto_I = CATnWrapper(arrayfun(@(x) plus_Random(full(squeeze(Pother_I(x,:))),Pr_Auto_I),1:size(Pother_I,1),'Un',0),1);
                        else
                            Pother_wAuto_I = [];
                        end
                        Poff_NonAverage_wAuto_I = CATnWrapper(arrayfun(@(x) plus_Random(full(squeeze(Poff_I(x,:))),Pr_Auto_I),1:size(Poff_I,1),'Un',0),1);
                        Non_wAuto_I = sum(Non_P(2:end,:),1)'.*Pon_wAuto_I;
                        Noff_wAuto_I = sum(Noff_P(2:end,:),1)'.*Poff_NonAverage_wAuto_I;
                        if (~isempty(Nother_P))
                            Nother_wAuto_I = sum(Nother_P(2:end,:),1)'.*Pother_wAuto_I;
                        end
                        ProbeSetMetrics.IntensityPredictions.Ioff_history_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Ioff_Pixel;
                        ProbeSetMetrics.IntensityPredictions.Non_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Non_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.Nother_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Nother_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.Noff_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Noff_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.P_Non_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Pon_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.P_Nother_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Pother_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.P_Noff_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Poff_I;%I over SI
                        ProbeSetMetrics.IntensityPredictions.P_Signal_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Pon_wAuto_I;
                        ProbeSetMetrics.IntensityPredictions.P_SignalOther_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Pother_wAuto_I;
                        ProbeSetMetrics.IntensityPredictions.P_SignalOffNonAverage_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Poff_NonAverage_wAuto_I; 
                    end
                    if computeConfusionStatistics
                        IsoIgnorantConfusion_I = confusionMatrixWrapper_MultiCell(Non_I,Noff_I);
                        if (~isempty(Nother_P))
                            IsoSpecificConfusion_I = confusionMatrixWrapper_MultiCell(Non_I,Noff_I+Nother_I);
                            IsoAgnosticConfusion_I = confusionMatrixWrapper_MultiCell(Non_I+Nother_I,Noff_I);
                        else
                            IsoSpecificConfusion_I = [];
                            IsoAgnosticConfusion_I = [];
                        end
                        IsoIgnorantConfusion_wAuto_I = confusionMatrixWrapper_MultiCell(Non_wAuto_I,Noff_wAuto_I);
                        if (~isempty(Nother_P))
                            IsoSpecificConfusion_wAuto_I = confusionMatrixWrapper_MultiCell(Non_wAuto_I,Noff_wAuto_I+Nother_wAuto_I);
                            IsoAgnosticConfusion_wAuto_I = confusionMatrixWrapper_MultiCell(Non_wAuto_I+Nother_wAuto_I,Noff_wAuto_I);
                        else
                            IsoSpecificConfusion_wAuto_I = [];
                            IsoAgnosticConfusion_wAuto_I = [];
                        end
                        ProbeSetMetrics.IntensityPredictions.IsoIgnorantConfusion_Intensity_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoIgnorantConfusion_I;
                        ProbeSetMetrics.IntensityPredictions.IsoSpecificConfusion_Intensity_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoSpecificConfusion_I;
                        ProbeSetMetrics.IntensityPredictions.IsoAgnosticConfusion_Intensity_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoAgnosticConfusion_I;
                        ProbeSetMetrics.IntensityPredictions.IsoIgnorantConfusion_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoIgnorantConfusion_wAuto_I;
                        ProbeSetMetrics.IntensityPredictions.IsoSpecificConfusion_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoSpecificConfusion_wAuto_I;
                        ProbeSetMetrics.IntensityPredictions.IsoAgnosticConfusion_wAuto_I_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoAgnosticConfusion_wAuto_I;
                    end
                    if computeIntensityStatistics && computeSignalStatistics
                        %Signal Prediction Calculation
                        x  = SI_Signal_wAuto_I;          % grid used to evaluate the CDFs
                        Px = Pon_wAuto_I;                % per-cell PMF on grid x
                        Py = Pz_domain_function(Pr_Auto_I);
                        % Per-cell signal CDF on grid x
                        Q_Signal_Func = @(c) cdf_from_atoms(x, ...
                            z_domain_function(x, squeeze(Px(c,:))), ...
                            Pz_domain_function(squeeze(Px(c,:))));
                        % Per-cell background CDF on grid x (shift by Ioff_Pixel(ci,c))
                        Q_Backgd_Func = @(c, ci) cdf_from_atoms(x, ...
                            z_domain_function(x + squeeze(Ioff_Pixel(ci,c)), Pr_Auto_I),Py);
                        % Evaluate CDFs
                        Qsignal = CATnWrapper(arrayfun(@(nth_cell) Q_Signal_Func(nth_cell), 1:size(Px,1), 'Un', 0), 1);
                        Qbackgd = CATnWrapper(arrayfun(@(nth_cell) Q_Backgd_Func(nth_cell, 1),       1:length(Cvec), 'Un', 0), 1);
                        % Differentiate CDFs on the SAME grid x to get PDFs
                        % Optional normalization kept but make it robust with eps
                        Psignal = CATnWrapper(arrayfun(@(nth_cell) ...
                            grad1(squeeze(Qsignal(nth_cell,:)), x) ./ max(eps, (max(squeeze(Qsignal(nth_cell,:))) - min(squeeze(Qsignal(nth_cell,:))))), ...
                            1:length(Cvec), 'Un', 0), 1);
                        Pbackgd = CATnWrapper(arrayfun(@(nth_cell) ...
                            grad1(squeeze(Qbackgd(nth_cell,:)), x) ./ max(eps, (max(squeeze(Qbackgd(nth_cell,:))) - min(squeeze(Qbackgd(nth_cell,:))))), ...
                            1:length(Cvec), 'Un', 0), 1);
                        % Combine and post-process on their intended grids
                        Psignal_minus_backgd = CATnWrapper(arrayfun(@(nth_cell) ...
                            minus_Random(squeeze(Psignal(nth_cell,:)), squeeze(Pbackgd(nth_cell,:))), ...
                            1:length(Cvec), 'Un', 0), 1);
                        Qsignal_minus_backgd = CATnWrapper(arrayfun(@(nth_cell) ...
                            cumsum(squeeze(Psignal_minus_backgd(nth_cell,:))), ...
                            1:length(Cvec), 'Un', 0), 1);
                        % Differentiate with respect to the correct grid for the difference (SI_SignalMinusBackgd_I)
                        Psignal_minus_backgd = CATnWrapper(arrayfun(@(nth_cell) ...
                            grad1(squeeze(Qsignal_minus_backgd(nth_cell,:)), SI_SignalMinusBackgd_I) ./ ...
                            max(eps, (max(squeeze(Qsignal_minus_backgd(nth_cell,:))) - min(squeeze(Qsignal_minus_backgd(nth_cell,:))))), ...
                            1:length(Cvec), 'Un', 0), 1);
                        ProbeSetMetrics.IntensityPredictions.QzCellBkg_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Qbackgd;
                        ProbeSetMetrics.IntensityPredictions.PzCellBkg_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Pbackgd;
                        ProbeSetMetrics.IntensityPredictions.QzSignalMinusBackgd_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Qsignal_minus_backgd;
                        ProbeSetMetrics.IntensityPredictions.PzSignalMinusBackgd_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Psignal_minus_backgd;
                        ProbeSetMetrics.IntensityPredictions.QzSignal_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Qsignal;
                        ProbeSetMetrics.IntensityPredictions.PzSignal_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = Psignal;
                    end
                    %Computational Threshold Calculations
                    vars = {'AP','PP','TP','FP','FN','FPR','FNR','TPR','TNR','FDR','FOR','PPV','NPV','Accuracy','BalancedAccuracy','F1','P4','MCC','CKC','FowlkesMallowsIndex','Accuracy'};
                    if computeIntensityStatistics && computeConfusionStatistics && computeThresholdStatistics
                        Positive_SpotCounts_IsoIgnorant_I_Matrix = IsoIgnorantConfusion_I.PP;
                        F1_ScoreCurve_IsoIgnorant_I_Matrix = IsoIgnorantConfusion_I.F1;
                        F2_ScoreCurve_IsoIgnorant_I_Matrix =  IsoIgnorantConfusion_I.Fbeta(2);
                        Fhalf_ScoreCurve_IsoIgnorant_I_Matrix =  IsoIgnorantConfusion_I.Fbeta(0.5);
                        MCC_ScoreCurve_IsoIgnorant_I_Matrix = IsoIgnorantConfusion_I.MCC;
                        P4_ScoreCurve_IsoIgnorant_I_Matrix = IsoIgnorantConfusion_I.P4;
                        %filtered curves
                        IsoIgnorant_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoIgnorant_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                        IsoIgnorant_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoIgnorant_I_Matrix(nth_cell,:))==z,1),IsoIgnorant_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                        % %unfiltered curves
                        % IsoIgnorant_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  Positive_SpotCounts_IsoIgnorant_I_Matrix(nth_cell,:),1:length(Cvec),'Un',0);
                        % IsoIgnorant_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) 1:size(Positive_SpotCounts_IsoIgnorant_I_Matrix,2),1:length(Cvec),'Un',0);
                        IsoIgnorant_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                        for nn = 1:length(Cvec)
                            if (loaded_TrueSpot_default_params)
                                IsoIgnorant_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                            end
                            if (~isempty(IsoIgnorant_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoIgnorant_I_Filtered_SpotCountCurves{nn},0))
                                IsoIgnorant_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoIgnorant_I_Filtered_SpotCountCurves{nn}))' IsoIgnorant_I_Filtered_SpotCountCurves{nn}'];
                            else
                                IsoIgnorant_I_param_struct_vector{nn}.sample_spot_table = [(1:3)' [1;zeros(1,2)']];
                            end
                        end
                        IsoIgnorant_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoIgnorant_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                        IsoIgnorant_I_scThresholdSuggestions =  [IsoIgnorant_I_scThresholdSuggestions{:}];
                        subfield_groups = {'pool','thstats'};
                        for v = 1:length(subfield_groups)
                            subfields = fieldnames(IsoIgnorant_I_scThresholdSuggestions(1).(subfield_groups{v}));
                            for subf = 1:length(subfields)
                                subf_vals = arrayfun(@(nn) IsoIgnorant_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoIgnorant_I_scThresholdSuggestions,2),'UniformOutput',0);
                                [IsoIgnorant_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                            end
                        end
                        IsoIgnorant_I_scThresholdSuggestions = rmfield(IsoIgnorant_I_scThresholdSuggestions,subfield_groups);
                        IsoIgnorant_I_TrueSpot_FilteredThreshold = [IsoIgnorant_I_scThresholdSuggestions.threshold];
                        IsoIgnorant_I_TrueSpot_FilteredThreshold(isnan(IsoIgnorant_I_TrueSpot_FilteredThreshold)) = 1;
                        IsoIgnorant_I_TrueSpot_FilteredThreshold(IsoIgnorant_I_TrueSpot_FilteredThreshold==0) = 1;
                        IsoIgnorant_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(IsoIgnorant_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoIgnorant_I_scThresholdSuggestions.sugg_m}));
                        IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                        IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold(IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                        F1_ScoreCurve_IsoIgnorant_I_Matrix(isnan(F1_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        F1_ScoreCurve_IsoIgnorant_I_Matrix(isnan(F1_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        F2_ScoreCurve_IsoIgnorant_I_Matrix(isnan(F2_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        Fhalf_ScoreCurve_IsoIgnorant_I_Matrix(isnan(Fhalf_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        P4_ScoreCurve_IsoIgnorant_I_Matrix(isnan(P4_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        MCC_ScoreCurve_IsoIgnorant_I_Matrix(isnan(MCC_ScoreCurve_IsoIgnorant_I_Matrix)) = 0;
                        IsoIgnorant_I_TrueSpot_SuggMedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoIgnorant_I_Matrix(nth_cell,IsoIgnorant_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_I_TS_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_TrueSpot_FilteredThresholdLocations));
                        IsoIgnorant_I_TSM_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_TrueSpot_SuggMedianFilteredThresholdLocations));
                        IsoIgnorant_I_F1_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_F1_ThresholdLocations));
                        IsoIgnorant_I_F2_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_F2_ThresholdLocations));
                        IsoIgnorant_I_Fhalf_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_Fhalf_ThresholdLocations));
                        IsoIgnorant_I_P4_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_P4_ThresholdLocations));
                        IsoIgnorant_I_MCC_CountMetricFunction = @(k) IsoIgnorantConfusion_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_I.(vars{k})),1:length(Cvec),IsoIgnorant_I_MCC_ThresholdLocations));
                        IsoIgnorant_SpotCountMetrics = [];
                        IsoIgnorant_SpotCountMetrics.TrueSpot.Thresholds = IsoIgnorant_I_TrueSpot_FilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoIgnorant_I_TrueSpot_SuggMedianFilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.F1.Thresholds = IsoIgnorant_I_F1_FilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.F2.Thresholds = IsoIgnorant_I_F2_FilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.Fhalf.Thresholds = IsoIgnorant_I_Fhalf_FilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.MCC.Thresholds = IsoIgnorant_I_MCC_FilteredThreshold;
                        IsoIgnorant_SpotCountMetrics.P4.Thresholds = IsoIgnorant_I_P4_FilteredThreshold;
                        for k = 1:length(vars)
                            IsoIgnorant_SpotCountMetrics.TrueSpot.(vars{k}) = IsoIgnorant_I_TS_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoIgnorant_I_TSM_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.F1.(vars{k}) = IsoIgnorant_I_F1_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.F2.(vars{k}) = IsoIgnorant_I_F2_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.Fhalf.(vars{k}) = IsoIgnorant_I_Fhalf_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.MCC.(vars{k}) = IsoIgnorant_I_MCC_CountMetricFunction(k);
                            IsoIgnorant_SpotCountMetrics.P4.(vars{k}) = IsoIgnorant_I_P4_CountMetricFunction(k);
                        end
                        ProbeSetMetrics.CountPredictions.IsoIgnorant_SpotCountMetrics_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoIgnorant_SpotCountMetrics;
                        if (~isempty(Nother_P))
                            IsoSpecificConfusion_I = confusionMatrixWrapper_MultiCell(Non_I,Noff_I+Nother_I);
                            IsoAgnosticConfusion_I = confusionMatrixWrapper_MultiCell(Non_I+Nother_I,Noff_I);
                            Positive_SpotCounts_IsoSpecific_I_Matrix = IsoSpecificConfusion_I.PP;
                            F1_ScoreCurve_IsoSpecific_I_Matrix = IsoSpecificConfusion_I.F1;
                            F2_ScoreCurve_IsoSpecific_I_Matrix =  IsoSpecificConfusion_I.Fbeta(2);
                            Fhalf_ScoreCurve_IsoSpecific_I_Matrix =  IsoSpecificConfusion_I.Fbeta(0.5);
                            MCC_ScoreCurve_IsoSpecific_I_Matrix = IsoSpecificConfusion_I.MCC;
                            P4_ScoreCurve_IsoSpecific_I_Matrix = IsoSpecificConfusion_I.P4;
                            IsoSpecific_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoSpecific_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                            IsoSpecific_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoSpecific_I_Matrix(nth_cell,:))==z,1),IsoSpecific_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                            IsoSpecific_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                            for nn = 1:length(Cvec)
                                if (loaded_TrueSpot_default_params)
                                    IsoSpecific_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                                end
                                if (~isempty(IsoSpecific_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoSpecific_I_Filtered_SpotCountCurves{nn},0))
                                    IsoSpecific_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoSpecific_I_Filtered_SpotCountCurves{nn}))' IsoSpecific_I_Filtered_SpotCountCurves{nn}'];
                                else
                                    IsoSpecific_I_param_struct_vector{nn}.sample_spot_table = [(1:3)' [1;zeros(1,2)']];
                                end
                            end
                            IsoSpecific_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoSpecific_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                            IsoSpecific_I_scThresholdSuggestions =  [IsoSpecific_I_scThresholdSuggestions{:}];
                            subfield_groups = {'pool','thstats'};
                            for v = 1:length(subfield_groups)
                                subfields = fieldnames(IsoSpecific_I_scThresholdSuggestions(1).(subfield_groups{v}));
                                for subf = 1:length(subfields)
                                    subf_vals = arrayfun(@(nn) IsoSpecific_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoSpecific_I_scThresholdSuggestions,2),'UniformOutput',0);
                                    [IsoSpecific_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                                end
                            end
                            IsoSpecific_I_scThresholdSuggestions = rmfield(IsoSpecific_I_scThresholdSuggestions,subfield_groups);
                            IsoSpecific_I_TrueSpot_FilteredThreshold = [IsoSpecific_I_scThresholdSuggestions.threshold];
                            IsoSpecific_I_TrueSpot_FilteredThreshold(isnan(IsoSpecific_I_TrueSpot_FilteredThreshold)) = 1;
                            IsoSpecific_I_TrueSpot_FilteredThreshold(IsoSpecific_I_TrueSpot_FilteredThreshold==0) = 1;
                            IsoSpecific_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(IsoSpecific_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoSpecific_I_scThresholdSuggestions.sugg_m}));
                            IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                            IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold(IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                            F1_ScoreCurve_IsoSpecific_I_Matrix(isnan(F1_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            F1_ScoreCurve_IsoSpecific_I_Matrix(isnan(F1_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            F2_ScoreCurve_IsoSpecific_I_Matrix(isnan(F2_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            Fhalf_ScoreCurve_IsoSpecific_I_Matrix(isnan(Fhalf_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            P4_ScoreCurve_IsoSpecific_I_Matrix(isnan(P4_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            MCC_ScoreCurve_IsoSpecific_I_Matrix(isnan(MCC_ScoreCurve_IsoSpecific_I_Matrix)) = 0;
                            IsoSpecific_I_TrueSpot_SuggMedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoSpecific_I_Matrix(nth_cell,IsoSpecific_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_I_TS_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_TrueSpot_FilteredThresholdLocations));
                            IsoSpecific_I_TSM_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_TrueSpot_SuggMedianFilteredThresholdLocations));
                            IsoSpecific_I_F1_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_F1_ThresholdLocations));
                            IsoSpecific_I_F2_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_F2_ThresholdLocations));
                            IsoSpecific_I_Fhalf_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_Fhalf_ThresholdLocations));
                            IsoSpecific_I_P4_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_P4_ThresholdLocations));
                            IsoSpecific_I_MCC_CountMetricFunction = @(k) IsoSpecificConfusion_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_I.(vars{k})),1:length(Cvec),IsoSpecific_I_MCC_ThresholdLocations));
                            IsoSpecific_SpotCountMetrics = [];
                            IsoSpecific_SpotCountMetrics.TrueSpot.Thresholds = IsoSpecific_I_TrueSpot_FilteredThreshold;
                            IsoSpecific_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoSpecific_I_TrueSpot_SuggMedianFilteredThreshold;
                            IsoSpecific_SpotCountMetrics.F1.Thresholds = IsoSpecific_I_F1_FilteredThreshold;
                            IsoSpecific_SpotCountMetrics.F2.Thresholds = IsoSpecific_I_F2_FilteredThreshold;
                            IsoSpecific_SpotCountMetrics.Fhalf.Thresholds = IsoSpecific_I_Fhalf_FilteredThreshold;
                            IsoSpecific_SpotCountMetrics.MCC.Thresholds = IsoSpecific_I_MCC_FilteredThreshold;
                            IsoSpecific_SpotCountMetrics.P4.Thresholds = IsoSpecific_I_P4_FilteredThreshold;
                            for k = 1:length(vars)
                                IsoSpecific_SpotCountMetrics.TrueSpot.(vars{k}) = IsoSpecific_I_TS_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoSpecific_I_TSM_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.F1.(vars{k}) = IsoSpecific_I_F1_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.F2.(vars{k}) = IsoSpecific_I_F2_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.Fhalf.(vars{k}) = IsoSpecific_I_Fhalf_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.MCC.(vars{k}) = IsoSpecific_I_MCC_CountMetricFunction(k);
                                IsoSpecific_SpotCountMetrics.P4.(vars{k}) = IsoSpecific_I_P4_CountMetricFunction(k);
                            end
                            ProbeSetMetrics.CountPredictions.IsoSpecific_SpotCountMetrics_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoSpecific_SpotCountMetrics;
                            Positive_SpotCounts_IsoAgnostic_I_Matrix = IsoAgnosticConfusion_I.PP;
                            F1_ScoreCurve_IsoAgnostic_I_Matrix = IsoAgnosticConfusion_I.F1;
                            F2_ScoreCurve_IsoAgnostic_I_Matrix =  IsoAgnosticConfusion_I.Fbeta(2);
                            Fhalf_ScoreCurve_IsoAgnostic_I_Matrix =  IsoAgnosticConfusion_I.Fbeta(0.5);
                            MCC_ScoreCurve_IsoAgnostic_I_Matrix = IsoAgnosticConfusion_I.MCC;
                            P4_ScoreCurve_IsoAgnostic_I_Matrix = IsoAgnosticConfusion_I.P4;
                            IsoAgnostic_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoAgnostic_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                            IsoAgnostic_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoAgnostic_I_Matrix(nth_cell,:))==z,1),IsoAgnostic_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                            IsoAgnostic_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                            for nn = 1:length(Cvec)
                                if (loaded_TrueSpot_default_params)
                                    IsoAgnostic_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                                end
                                if (~isempty(IsoAgnostic_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoAgnostic_I_Filtered_SpotCountCurves{nn},0))
                                    IsoAgnostic_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoAgnostic_I_Filtered_SpotCountCurves{nn}))' IsoAgnostic_I_Filtered_SpotCountCurves{nn}'];
                                else
                                    IsoAgnostic_I_param_struct_vector{nn}.sample_spot_table =  [(1:3)' [1;zeros(1,2)']];
                                end
                            end
                            IsoAgnostic_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoAgnostic_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                            IsoAgnostic_I_scThresholdSuggestions =  [IsoAgnostic_I_scThresholdSuggestions{:}];
                            subfield_groups = {'pool','thstats'};
                            for v = 1:length(subfield_groups)
                                subfields = fieldnames(IsoAgnostic_I_scThresholdSuggestions(1).(subfield_groups{v}));
                                for subf = 1:length(subfields)
                                    subf_vals = arrayfun(@(nn) IsoAgnostic_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoAgnostic_I_scThresholdSuggestions,2),'UniformOutput',0);
                                    [IsoAgnostic_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                                end
                            end
                            IsoAgnostic_I_scThresholdSuggestions = rmfield(IsoAgnostic_I_scThresholdSuggestions,subfield_groups);
                            IsoAgnostic_I_TrueSpot_FilteredThreshold = [IsoAgnostic_I_scThresholdSuggestions.threshold];
                            IsoAgnostic_I_TrueSpot_FilteredThreshold(isnan(IsoAgnostic_I_TrueSpot_FilteredThreshold)) = 1;
                            IsoAgnostic_I_TrueSpot_FilteredThreshold(IsoAgnostic_I_TrueSpot_FilteredThreshold==0) = 1;
                            IsoAgnostic_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(IsoAgnostic_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoAgnostic_I_scThresholdSuggestions.sugg_m}));
                            IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                            IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold(IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                            F1_ScoreCurve_IsoAgnostic_I_Matrix(isnan(F1_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            F1_ScoreCurve_IsoAgnostic_I_Matrix(isnan(F1_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            F2_ScoreCurve_IsoAgnostic_I_Matrix(isnan(F2_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            Fhalf_ScoreCurve_IsoAgnostic_I_Matrix(isnan(Fhalf_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            P4_ScoreCurve_IsoAgnostic_I_Matrix(isnan(P4_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            MCC_ScoreCurve_IsoAgnostic_I_Matrix(isnan(MCC_ScoreCurve_IsoAgnostic_I_Matrix)) = 0;
                            IsoAgnostic_I_TrueSpot_SuggMedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoAgnostic_I_Matrix(nth_cell,IsoAgnostic_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_I_TS_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_TrueSpot_FilteredThresholdLocations));
                            IsoAgnostic_I_TSM_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_TrueSpot_SuggMedianFilteredThresholdLocations));
                            IsoAgnostic_I_F1_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_F1_ThresholdLocations));
                            IsoAgnostic_I_F2_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_F2_ThresholdLocations));
                            IsoAgnostic_I_Fhalf_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_Fhalf_ThresholdLocations));
                            IsoAgnostic_I_P4_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_P4_ThresholdLocations));
                            IsoAgnostic_I_MCC_CountMetricFunction = @(k) IsoAgnosticConfusion_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_I.(vars{k})),1:length(Cvec),IsoAgnostic_I_MCC_ThresholdLocations));
                            IsoAgnostic_SpotCountMetrics = [];
                            IsoAgnostic_SpotCountMetrics.TrueSpot.Thresholds = IsoAgnostic_I_TrueSpot_FilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoAgnostic_I_TrueSpot_SuggMedianFilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.F1.Thresholds = IsoAgnostic_I_F1_FilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.F2.Thresholds = IsoAgnostic_I_F2_FilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.Fhalf.Thresholds = IsoAgnostic_I_Fhalf_FilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.MCC.Thresholds = IsoAgnostic_I_MCC_FilteredThreshold;
                            IsoAgnostic_SpotCountMetrics.P4.Thresholds = IsoAgnostic_I_P4_FilteredThreshold;
                            for k = 1:length(vars)
                                IsoAgnostic_SpotCountMetrics.TrueSpot.(vars{k}) = IsoAgnostic_I_TS_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoAgnostic_I_TSM_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.F1.(vars{k}) = IsoAgnostic_I_F1_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.F2.(vars{k}) = IsoAgnostic_I_F2_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.Fhalf.(vars{k}) = IsoAgnostic_I_Fhalf_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.MCC.(vars{k}) = IsoAgnostic_I_MCC_CountMetricFunction(k);
                                IsoAgnostic_SpotCountMetrics.P4.(vars{k}) = IsoAgnostic_I_P4_CountMetricFunction(k);
                            end
                            ProbeSetMetrics.CountPredictions.IsoAgnostic_SpotCountMetrics_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoAgnostic_SpotCountMetrics;
                        else
                            ProbeSetMetrics.CountPredictions.IsoSpecific_SpotCountMetrics_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                            ProbeSetMetrics.CountPredictions.IsoAgnostic_SpotCountMetrics_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                        end
                    end
                    %% with Auto
                    vars = {'AP','PP','TP','FP','FN','FPR','FNR','TPR','TNR','FDR','FOR','PPV','NPV','Accuracy','BalancedAccuracy','F1','P4','MCC','CKC','FowlkesMallowsIndex','Accuracy'};
                    if computeIntensityStatistics && computeConfusionStatistics && computeThresholdStatistics
                        Positive_SpotCounts_IsoIgnorant_wAuto_I_Matrix = IsoIgnorantConfusion_wAuto_I.PP;
                        F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix = IsoIgnorantConfusion_wAuto_I.F1;
                        F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix =  IsoIgnorantConfusion_wAuto_I.Fbeta(2);
                        Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix =  IsoIgnorantConfusion_wAuto_I.Fbeta(0.5);
                        MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix = IsoIgnorantConfusion_wAuto_I.MCC;
                        P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix = IsoIgnorantConfusion_wAuto_I.P4;
                        %filtered curves
                        IsoIgnorant_wAuto_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoIgnorant_wAuto_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                        IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoIgnorant_wAuto_I_Matrix(nth_cell,:))==z,1),IsoIgnorant_wAuto_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                        % %unfiltered curves
                        % IsoIgnorant_wAuto_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  Positive_SpotCounts_IsoIgnorant_wAuto_I_Matrix(nth_cell,:),1:length(Cvec),'Un',0);
                        % IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) 1:size(Positive_SpotCounts_IsoIgnorant_wAuto_I_Matrix,2),1:length(Cvec),'Un',0);
                        IsoIgnorant_wAuto_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                        for nn = 1:length(Cvec)
                            if (loaded_TrueSpot_default_params)
                                IsoIgnorant_wAuto_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                            end
                            if (~isempty(IsoIgnorant_wAuto_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoIgnorant_wAuto_I_Filtered_SpotCountCurves{nn},0))
                                IsoIgnorant_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoIgnorant_wAuto_I_Filtered_SpotCountCurves{nn}))' IsoIgnorant_wAuto_I_Filtered_SpotCountCurves{nn}'];
                            else
                                IsoIgnorant_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:3)' [1;zeros(1,2)']];
                            end
                        end
                        IsoIgnorant_wAuto_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoIgnorant_wAuto_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                        IsoIgnorant_wAuto_I_scThresholdSuggestions =  [IsoIgnorant_wAuto_I_scThresholdSuggestions{:}];
                        subfield_groups = {'pool','thstats'};
                        for v = 1:length(subfield_groups)
                            subfields = fieldnames(IsoIgnorant_wAuto_I_scThresholdSuggestions(1).(subfield_groups{v}));
                            for subf = 1:length(subfields)
                                subf_vals = arrayfun(@(nn) IsoIgnorant_wAuto_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoIgnorant_wAuto_I_scThresholdSuggestions,2),'UniformOutput',0);
                                [IsoIgnorant_wAuto_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                            end
                        end
                        IsoIgnorant_wAuto_I_scThresholdSuggestions = rmfield(IsoIgnorant_wAuto_I_scThresholdSuggestions,subfield_groups);
                        IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold = [IsoIgnorant_wAuto_I_scThresholdSuggestions.threshold];
                        IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold(isnan(IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold)) = 1;
                        IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold(IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold==0) = 1;
                        IsoIgnorant_wAuto_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoIgnorant_wAuto_I_scThresholdSuggestions.sugg_m}));
                        IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                        IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                        F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(isnan(MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix)) = 0;
                        IsoIgnorant_wAuto_I_TrueSpot_MedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoIgnorant_wAuto_I_Matrix(nth_cell,IsoIgnorant_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                        IsoIgnorant_wAuto_I_TS_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_TrueSpot_FilteredThresholdLocations));
                        IsoIgnorant_wAuto_I_TSM_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_TrueSpot_MedianFilteredThresholdLocations));
                        IsoIgnorant_wAuto_I_F1_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_F1_ThresholdLocations));
                        IsoIgnorant_wAuto_I_F2_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_F2_ThresholdLocations));
                        IsoIgnorant_wAuto_I_Fhalf_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_Fhalf_ThresholdLocations));
                        IsoIgnorant_wAuto_I_P4_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_P4_ThresholdLocations));
                        IsoIgnorant_wAuto_I_MCC_CountMetricFunction = @(k) IsoIgnorantConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoIgnorantConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoIgnorant_wAuto_I_MCC_ThresholdLocations));
                        IsoIgnorant_wAuto_SpotCountMetrics = [];
                        IsoIgnorant_wAuto_SpotCountMetrics.TrueSpot.Thresholds = IsoIgnorant_wAuto_I_TrueSpot_FilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoIgnorant_wAuto_I_TrueSpot_SuggMedianFilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.F1.Thresholds = IsoIgnorant_wAuto_I_F1_FilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.F2.Thresholds = IsoIgnorant_wAuto_I_F2_FilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.Fhalf.Thresholds = IsoIgnorant_wAuto_I_Fhalf_FilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.MCC.Thresholds = IsoIgnorant_wAuto_I_MCC_FilteredThreshold;
                        IsoIgnorant_wAuto_SpotCountMetrics.P4.Thresholds = IsoIgnorant_wAuto_I_P4_FilteredThreshold;
                        for k = 1:length(vars)
                            IsoIgnorant_wAuto_SpotCountMetrics.TrueSpot.(vars{k}) = IsoIgnorant_wAuto_I_TS_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoIgnorant_wAuto_I_TSM_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.F1.(vars{k}) = IsoIgnorant_wAuto_I_F1_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.F2.(vars{k}) = IsoIgnorant_wAuto_I_F2_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.Fhalf.(vars{k}) = IsoIgnorant_wAuto_I_Fhalf_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.MCC.(vars{k}) = IsoIgnorant_wAuto_I_MCC_CountMetricFunction(k);
                            IsoIgnorant_wAuto_SpotCountMetrics.P4.(vars{k}) = IsoIgnorant_wAuto_I_P4_CountMetricFunction(k);
                        end
                        ProbeSetMetrics.CountPredictions.IsoIgnorant_wAuto_SpotCounts_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoIgnorant_wAuto_SpotCountMetrics;
                        if (~isempty(Nother_P))
                            Positive_SpotCounts_IsoSpecific_wAuto_I_Matrix = IsoSpecificConfusion_wAuto_I.PP;
                            F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix = IsoSpecificConfusion_wAuto_I.F1;
                            F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix =  IsoSpecificConfusion_wAuto_I.Fbeta(2);
                            Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix =  IsoSpecificConfusion_wAuto_I.Fbeta(0.5);
                            MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix = IsoSpecificConfusion_wAuto_I.MCC;
                            P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix = IsoSpecificConfusion_wAuto_I.P4;
                            IsoSpecific_wAuto_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoSpecific_wAuto_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                            IsoSpecific_wAuto_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoSpecific_wAuto_I_Matrix(nth_cell,:))==z,1),IsoSpecific_wAuto_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                            IsoSpecific_wAuto_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                            for nn = 1:length(Cvec)
                                if (loaded_TrueSpot_default_params)
                                    IsoSpecific_wAuto_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                                end
                                if (~isempty(IsoSpecific_wAuto_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoSpecific_wAuto_I_Filtered_SpotCountCurves{nn},0))
                                    IsoSpecific_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoSpecific_wAuto_I_Filtered_SpotCountCurves{nn}))' IsoSpecific_wAuto_I_Filtered_SpotCountCurves{nn}'];
                                else
                                    IsoSpecific_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:3)' [1;zeros(1,2)']];
                                end
                            end
                            IsoSpecific_wAuto_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoSpecific_wAuto_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                            IsoSpecific_wAuto_I_scThresholdSuggestions =  [IsoSpecific_wAuto_I_scThresholdSuggestions{:}];
                            subfield_groups = {'pool','thstats'};
                            for v = 1:length(subfield_groups)
                                subfields = fieldnames(IsoSpecific_wAuto_I_scThresholdSuggestions(1).(subfield_groups{v}));
                                for subf = 1:length(subfields)
                                    subf_vals = arrayfun(@(nn) IsoSpecific_wAuto_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoSpecific_wAuto_I_scThresholdSuggestions,2),'UniformOutput',0);
                                    [IsoSpecific_wAuto_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                                end
                            end
                            IsoSpecific_wAuto_I_scThresholdSuggestions = rmfield(IsoSpecific_wAuto_I_scThresholdSuggestions,subfield_groups);
                            IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold = [IsoSpecific_wAuto_I_scThresholdSuggestions.threshold];
                            IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold(isnan(IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold)) = 1;
                            IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold(IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold==0) = 1;
                            IsoSpecific_wAuto_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoSpecific_wAuto_I_scThresholdSuggestions.sugg_m}));
                            IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                            IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                            F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix(isnan(MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix)) = 0;
                            IsoSpecific_wAuto_I_TrueSpot_MedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoSpecific_wAuto_I_Matrix(nth_cell,IsoSpecific_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoSpecific_wAuto_I_TS_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_TrueSpot_FilteredThresholdLocations));
                            IsoSpecific_wAuto_I_TSM_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_TrueSpot_MedianFilteredThresholdLocations));
                            IsoSpecific_wAuto_I_F1_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_F1_ThresholdLocations));
                            IsoSpecific_wAuto_I_F2_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_F2_ThresholdLocations));
                            IsoSpecific_wAuto_I_Fhalf_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_Fhalf_ThresholdLocations));
                            IsoSpecific_wAuto_I_P4_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_P4_ThresholdLocations));
                            IsoSpecific_wAuto_I_MCC_CountMetricFunction = @(k) IsoSpecificConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoSpecificConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoSpecific_wAuto_I_MCC_ThresholdLocations));
                            IsoSpecific_wAuto_SpotCountMetrics = [];
                            IsoSpecific_wAuto_SpotCountMetrics.TrueSpot.Thresholds = IsoSpecific_wAuto_I_TrueSpot_FilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoSpecific_wAuto_I_TrueSpot_SuggMedianFilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.F1.Thresholds = IsoSpecific_wAuto_I_F1_FilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.F2.Thresholds = IsoSpecific_wAuto_I_F2_FilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.Fhalf.Thresholds = IsoSpecific_wAuto_I_Fhalf_FilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.MCC.Thresholds = IsoSpecific_wAuto_I_MCC_FilteredThreshold;
                            IsoSpecific_wAuto_SpotCountMetrics.P4.Thresholds = IsoSpecific_wAuto_I_P4_FilteredThreshold;
                            for k = 1:length(vars)
                                IsoSpecific_wAuto_SpotCountMetrics.TrueSpot.(vars{k}) = IsoSpecific_wAuto_I_TS_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoSpecific_wAuto_I_TSM_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.F1.(vars{k}) = IsoSpecific_wAuto_I_F1_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.F2.(vars{k}) = IsoSpecific_wAuto_I_F2_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.Fhalf.(vars{k}) = IsoSpecific_wAuto_I_Fhalf_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.MCC.(vars{k}) = IsoSpecific_wAuto_I_MCC_CountMetricFunction(k);
                                IsoSpecific_wAuto_SpotCountMetrics.P4.(vars{k}) = IsoSpecific_wAuto_I_P4_CountMetricFunction(k);
                            end
                            ProbeSetMetrics.CountPredictions.IsoSpecific_wAuto_SpotCounts_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoSpecific_wAuto_SpotCountMetrics;
                            Positive_SpotCounts_IsoAgnostic_wAuto_I_Matrix = IsoAgnosticConfusion_wAuto_I.PP;
                            F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix = IsoAgnosticConfusion_wAuto_I.F1;
                            F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix =  IsoAgnosticConfusion_wAuto_I.Fbeta(2);
                            Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix =  IsoAgnosticConfusion_wAuto_I.Fbeta(0.5);
                            MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix = IsoAgnosticConfusion_wAuto_I.MCC;
                            P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix = IsoAgnosticConfusion_wAuto_I.P4;
                            IsoAgnostic_wAuto_I_Filtered_SpotCountCurves = arrayfun(@(nth_cell)  unique(round(Positive_SpotCounts_IsoAgnostic_wAuto_I_Matrix(nth_cell,:)),'stable'),1:length(Cvec),'Un',0);
                            IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes = arrayfun(@(nth_cell) arrayfun(@(z) find(round(Positive_SpotCounts_IsoAgnostic_wAuto_I_Matrix(nth_cell,:))==z,1),IsoAgnostic_wAuto_I_Filtered_SpotCountCurves{nth_cell}),1:length(Cvec),'Un',0);
                            IsoAgnostic_wAuto_I_param_struct_vector = arrayfun(@(x) RNAThreshold.genEmptyThresholdParamStruct(),1:length(Cvec),'Un',0);
                            for nn = 1:length(Cvec)
                                if (loaded_TrueSpot_default_params)
                                    IsoAgnostic_wAuto_I_param_struct_vector{nn} = TrueSpotDefaultThParameters;
                                end
                                if (~isempty(IsoAgnostic_wAuto_I_Filtered_SpotCountCurves{nn})&&~isequal(IsoAgnostic_wAuto_I_Filtered_SpotCountCurves{nn},0))
                                    IsoAgnostic_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:length(IsoAgnostic_wAuto_I_Filtered_SpotCountCurves{nn}))' IsoAgnostic_wAuto_I_Filtered_SpotCountCurves{nn}'];
                                else
                                    IsoAgnostic_wAuto_I_param_struct_vector{nn}.sample_spot_table = [(1:3)' [1;zeros(1,2)']];
                                end
                            end
                            IsoAgnostic_wAuto_I_scThresholdSuggestions = arrayfun(@(nn) RNAThreshold.scoreThresholdSuggestions(RNAThreshold.estimateThreshold(IsoAgnostic_wAuto_I_param_struct_vector{nn})),1:length(Cvec),'Un',0);
                            IsoAgnostic_wAuto_I_scThresholdSuggestions =  [IsoAgnostic_wAuto_I_scThresholdSuggestions{:}];
                            subfield_groups = {'pool','thstats'};
                            for v = 1:length(subfield_groups)
                                subfields = fieldnames(IsoAgnostic_wAuto_I_scThresholdSuggestions(1).(subfield_groups{v}));
                                for subf = 1:length(subfields)
                                    subf_vals = arrayfun(@(nn) IsoAgnostic_wAuto_I_scThresholdSuggestions(nn).(subfield_groups{v}).(subfields{subf}),1:size(IsoAgnostic_wAuto_I_scThresholdSuggestions,2),'UniformOutput',0);
                                    [IsoAgnostic_wAuto_I_scThresholdSuggestions.(subfields{subf})] = subf_vals{:};
                                end
                            end
                            IsoAgnostic_wAuto_I_scThresholdSuggestions = rmfield(IsoAgnostic_wAuto_I_scThresholdSuggestions,subfield_groups);
                            IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold = [IsoAgnostic_wAuto_I_scThresholdSuggestions.threshold];
                            IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold(isnan(IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold)) = 1;
                            IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold(IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold==0) = 1;
                            IsoAgnostic_wAuto_I_TrueSpot_FilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold = ceil(cellfun(@(x) median(x,'omitnan'),{IsoAgnostic_wAuto_I_scThresholdSuggestions.sugg_m}));
                            IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(isnan(IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold)) = 1;
                            IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold==0) = 1;
                            F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(isnan(MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix)) = 0;
                            IsoAgnostic_wAuto_I_TrueSpot_MedianFilteredThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold(nth_cell)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_F1_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_F1_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F1_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_F2_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_F2_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(F2_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_Fhalf_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_Fhalf_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(Fhalf_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_P4_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_P4_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(P4_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_MCC_FilteredThreshold = cell2mat(arrayfun(@(nth_cell) find(MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_MCC_ThresholdLocations = cell2mat(arrayfun(@(nth_cell) IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell}(find(MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})==max(MCC_ScoreCurve_IsoAgnostic_wAuto_I_Matrix(nth_cell,IsoAgnostic_wAuto_I_Filtered_SpotCountIndexes{nth_cell})),1)),1:length(Cvec),'Un',0));
                            IsoAgnostic_wAuto_I_TS_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_TrueSpot_FilteredThresholdLocations));
                            IsoAgnostic_wAuto_I_TSM_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_TrueSpot_MedianFilteredThresholdLocations));
                            IsoAgnostic_wAuto_I_F1_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_F1_ThresholdLocations));
                            IsoAgnostic_wAuto_I_F2_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_F2_ThresholdLocations));
                            IsoAgnostic_wAuto_I_Fhalf_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_Fhalf_ThresholdLocations));
                            IsoAgnostic_wAuto_I_P4_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_P4_ThresholdLocations));
                            IsoAgnostic_wAuto_I_MCC_CountMetricFunction = @(k) IsoAgnosticConfusion_wAuto_I.(vars{k})(sub2ind(size(IsoAgnosticConfusion_wAuto_I.(vars{k})),1:length(Cvec),IsoAgnostic_wAuto_I_MCC_ThresholdLocations));
                            IsoAgnostic_wAuto_SpotCountMetrics = [];
                            IsoAgnostic_wAuto_SpotCountMetrics.TrueSpot.Thresholds = IsoAgnostic_wAuto_I_TrueSpot_FilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.Thresholds = IsoAgnostic_wAuto_I_TrueSpot_SuggMedianFilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.F1.Thresholds = IsoAgnostic_wAuto_I_F1_FilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.F2.Thresholds = IsoAgnostic_wAuto_I_F2_FilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.Fhalf.Thresholds = IsoAgnostic_wAuto_I_Fhalf_FilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.MCC.Thresholds = IsoAgnostic_wAuto_I_MCC_FilteredThreshold;
                            IsoAgnostic_wAuto_SpotCountMetrics.P4.Thresholds = IsoAgnostic_wAuto_I_P4_FilteredThreshold;
                            for k = 1:length(vars)
                                IsoAgnostic_wAuto_SpotCountMetrics.TrueSpot.(vars{k}) = IsoAgnostic_wAuto_I_TS_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.TrueSpot_SuggMedian.(vars{k}) = IsoAgnostic_wAuto_I_TSM_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.F1.(vars{k}) = IsoAgnostic_wAuto_I_F1_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.F2.(vars{k}) = IsoAgnostic_wAuto_I_F2_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.Fhalf.(vars{k}) = IsoAgnostic_wAuto_I_Fhalf_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.MCC.(vars{k}) = IsoAgnostic_wAuto_I_MCC_CountMetricFunction(k);
                                IsoAgnostic_wAuto_SpotCountMetrics.P4.(vars{k}) = IsoAgnostic_wAuto_I_P4_CountMetricFunction(k);
                            end
                            ProbeSetMetrics.CountPredictions.IsoAgnostic_wAuto_SpotCounts_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = IsoAgnostic_wAuto_SpotCountMetrics;
                        else
                            ProbeSetMetrics.CountPredictions.IsoSpecific_wAuto_SpotCounts_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                            ProbeSetMetrics.CountPredictions.IsoAgnostic_wAuto_SpotCounts_ModelTemperatureDilutionVector{m_unique_loci,t_unique_loci,d_unique_loci} = [];
                        end
                    end
                end
            end
        end
    end
end
ModelMetrics.ProbeSetMetrics = ProbeSetMetrics;
end
