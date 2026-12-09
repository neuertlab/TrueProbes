function val = NoFieldDefaultParameterValue(param)

switch param
    case 'Formamide_Tm_ShiftRate_Percent'
        val = 0.65;
    case 'DMSO_Tm_ShiftRate_Percent'
        val = 0.75;
    case 'Urea_Tm_ShiftRate_Molar'
        val = 2.25;
    case 'Formamide_Tm_ShiftRate_Molar_ProbeGC_Slope'
       val = 0.453;
    case 'Formamide_Tm_ShiftRate_Molar_ProbeGC_Intercept'
        val = -2.88;
    case 'ReferenceSpotThresholdParameterFile'
        val = 'data/TS_DefaultParams.mat';
    case 'EquilibriumThermodynamic_MainPars'
        val = {...
        'src/thirdparty/VarGibbs-4.1/P-BS86.par',...
        'src/thirdparty/VarGibbs-4.1/AOP-SL96.par',...
        'src/thirdparty/VarGibbs-4.1/AOP-SL98.par',...
        'src/thirdparty/VarGibbs-4.1/P-SG96.par',...
        'src/thirdparty/VarGibbs-4.1/P-SL04.par',...
        'src/thirdparty/VarGibbs-4.1/P-AL97WC.par',...
        'src/thirdparty/VarGibbs-4.1/AOP-RJ21KE.par',...
        'src/thirdparty/VarGibbs-4.1/AOP-OW04-69.par'};
    case 'EquilibriumThermodynamic_Additional_Pars'
        val = {[],[],[],[],[],[],[],{'src/thirdparty/VarGibbs-4.1/AOP-MM-60.par'}};
    case 'EquilibriumThermodynamic_ModelNames'
        val = {'Bres86','Sant96','Sant98','Sugi96','Sant04','Allawi97','Rejali21','Martins24'};
    case 'AssociationThermodynamic_MainPars'
        val = {'src/thirdparty/VarGibbs-4.1/AOP-RJ21KA.par'};
    case 'AssociationThermodynamic_ModelNames'
        val = {'Rejali21'};
    case 'DisassociationThermodynamic_MainPars'
        val = {'src/thirdparty/VarGibbs-4.1/AOP-RJ21KD.par'};
    case 'DisassociationThermodynamic_ModelNames'
        val = {'Rejali21'};
    case 'EquilibriumHeatCapacity_ModelNames'
        val = 'Rissone25';
    case 'EquilibriumHeatCapacity_ModelPars'
        val = 'src/thirdparty/VarGibbs-4.1/AOP-PR25.par';
    case 'HybridizationTemperature'
        val = 25;
    case 'PrimerConcentration'
        val = 50/10^6;
    case 'SaltConcentration'
        val = 0.3;
    case 'HybridizationBuffer_FormamideMethod'
        val = 1;
    case 'HybridizationBuffer_Urea_Molarity'
        val = 0;
    case 'HybridizationBuffer_Formamide_Molarity'
        val = 0;
    case 'HybridizationBuffer_Formamide_Percentage'
        val = 0;
    case 'HybridizationBuffer_DMSO_Percentage'
        val = 0;
    case 'SecondaryStructureIdentification'
        val = struct();
        val.gapOpenPenalty = 5;
        val.extendGapPenalty = NaN;
        val.scoring_matrix = [-1,-1,-1,1;-1,-1,1,-1;-1,1,-1,-1;1,-1,-1,-1;];
    case 'GeneTableIndexGenerationParameters'
        val = struct();
        val.selectedVariables = {'ProbeSequence','Name','Alignment'};
        val.storedVariableNames = {'ProbeSequence','Name','ProbeAlignment','TargetAlignment'};
        val.storedVariableTypes = {'string','string','string','string'};
    case 'AssociationHeatCapacity_ModelNames'
        val = {};   
    case 'DisassociationHeatCapacity_ModelNames'
        val = {};
    case 'AssociationHeatCapacity_ModelPars'
        val = {};        
    case 'DisassociationHeatCapacity_ModelPars'
        val = {};        
    case 'clusterProfile'
        val = 'local';
    case 'parquetReadSize'
        val = 'rowgroup';
    case {'computeMultiFluorophoreLabelingStatistics',...
            'computeMultiFluorophoreLabelingPMFstatistics',...
            'computeConfusionStatistics',...
            'computeIntensityStatistics',...
            'computeSignalStatistics',...
            'computeThresholdStatistics'}
        val = false;
    case 'ReferenceSpotImageSummaryFile'
        val = 'data/istats/imgStatsSummary_240515.tsv';
    otherwise
        val = {};
end



end