function [CtN,p_TargetSites_Bound,c_TargetSites_Bound,Ct,Pt_ModelCellVector,tHit] = A_DetectionSolverWrapper_V5(ModelSolverFunctions,v,Pset,settings,nExpressionMatrix,Tvec,Mvec,Dvec,Cvec,Tref,CProbes_Free,DoesProbeBindSite,Js_RNA,Js_DNA,Js_Sites,Names,ON_IDs_specific,ON_IDs_agnostic,OFF_IDs,Dnat,conditions)
%% This function computes probability and concentration of on/off-targets having any number of binding sites bound by probes.
% given equilibrium probe concentrations and handle functions for
% converting free concentrations of probes and targets into concentration of probes bound targets.
m = v(1);
t = v(2);
d = v(3);
Js = @(x) find(sum(squeeze(sum(DoesProbeBindSite(x,:,:),1)),2)>0);
Sx = unique(cell2mat(arrayfun(@(x) find(sum(DoesProbeBindSite(Pset,x,:),1)>0)',Js(Pset),'Un',0)));
pRNA_TargetSites_Bound_Func = ModelSolverFunctions.pRNA_TargetSites_Bound_Func;
pDNA_TargetSites_Bound_Func = ModelSolverFunctions.pDNA_TargetSites_Bound_Func;
cRNA_TargetSites_Bound_Func= ModelSolverFunctions.cRNA_TargetSites_Bound_Func;
cDNA_TargetSites_Bound_Func = ModelSolverFunctions.cDNA_TargetSites_Bound_Func;
if (ModelSolverFunctions.solverType==0)
    tsList_RNA = ModelSolverFunctions.Paired_RNATargetSites;
    tsList_DNA = ModelSolverFunctions.Paired_DNATargetSites;
elseif (ModelSolverFunctions.solverType==4)
    ptsList_RNA = ModelSolverFunctions.Paired_RNAProbeTargetSites;
    ptsList_DNA = ModelSolverFunctions.Paired_DNAProbeTargetSites;
end
switch ModelSolverFunctions.solverType
    case 0
        if (~isempty(Js_RNA(Pset)))
            pRNA_TargetSites_Bound = pRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,tsList_RNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cRNA_TargetSites_Bound = cRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,tsList_RNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
        if (~isempty(Js_DNA(Pset)))
            pDNA_TargetSites_Bound = pDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,tsList_DNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cDNA_TargetSites_Bound = cDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,tsList_DNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
    case 1
        if (~isempty(Js_RNA(Pset)))
            pRNA_TargetSites_Bound = pRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cRNA_TargetSites_Bound = cRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
        if (~isempty(Js_DNA(Pset)))
            pDNA_TargetSites_Bound = pDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cDNA_TargetSites_Bound = cDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
    case 2
        if (~isempty(Js_RNA(Pset)))
            pRNA_TargetSites_Bound = pRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cRNA_TargetSites_Bound = cRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
        if (~isempty(Js_DNA(Pset)))
            pDNA_TargetSites_Bound = pDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cDNA_TargetSites_Bound = cDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
    case 3
        if (~isempty(Js_RNA(Pset)))
            pRNA_TargetSites_Bound = pRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,ptsList_RNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cRNA_TargetSites_Bound = cRNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,ptsList_RNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
        if (~isempty(Js_DNA(Pset)))
            pDNA_TargetSites_Bound = pDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,ptsList_DNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
            cDNA_TargetSites_Bound = cDNA_TargetSites_Bound_Func(CProbes_Free,Tvec,Tref,ptsList_DNA,Mvec,Cvec,nExpressionMatrix,Dnat,conditions);
        end
end
if (~isempty(Js_RNA(Pset)))
    pRNA_TargetSites_Bound(isnan(pRNA_TargetSites_Bound)) = 0;
    cRNA_TargetSites_Bound(isnan(cRNA_TargetSites_Bound)) = 0;
end
if (~isempty(Js_DNA(Pset)))
    pDNA_TargetSites_Bound(isnan(pDNA_TargetSites_Bound)) = 0;
    cDNA_TargetSites_Bound(isnan(cDNA_TargetSites_Bound)) = 0;
end

switch ModelSolverFunctions.solverType
    case 0
        %check if Mvec or Cvec length greater than 1
        p_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        c_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        if (~isempty(Js_RNA(Pset)))
            [pList_pRNA,subtsList_pRNA,mList_pRNA,cList_pRNA] = ind2sub(size(pRNA_TargetSites_Bound),find(pRNA_TargetSites_Bound>0));
            [pList_cRNA,subtsList_cRNA,mList_cRNA,cList_cRNA] = ind2sub(size(cRNA_TargetSites_Bound),find(cRNA_TargetSites_Bound>0));
            p_TargetSites_Bound(sub2ind(size(p_TargetSites_Bound),...
                pList_pRNA,tsList_RNA(1,subtsList_pRNA)',tsList_RNA(2,subtsList_pRNA)',...
                mList_pRNA,cList_pRNA)) = pRNA_TargetSites_Bound(sub2ind(size(pRNA_TargetSites_Bound),pList_pRNA,subtsList_pRNA,mList_pRNA,cList_pRNA));
            c_TargetSites_Bound(sub2ind(size(c_TargetSites_Bound),...
                pList_cRNA,tsList_RNA(1,subtsList_cRNA)',tsList_RNA(2,subtsList_cRNA)',...
                mList_cRNA,cList_cRNA)) = cRNA_TargetSites_Bound(sub2ind(size(cRNA_TargetSites_Bound),pList_cRNA,subtsList_cRNA,mList_cRNA,cList_cRNA));
        end
        if (~isempty(Js_DNA(Pset)))
            [pList_pDNA,subtsList_pDNA,mList_pDNA,cList_pDNA] = ind2sub(size(pDNA_TargetSites_Bound),find(pDNA_TargetSites_Bound>0));
            [pList_cDNA,subtsList_cDNA,mList_cDNA,cList_cDNA] = ind2sub(size(cDNA_TargetSites_Bound),find(cDNA_TargetSites_Bound>0));
            p_TargetSites_Bound(sub2ind(size(p_TargetSites_Bound),...
                pList_pDNA,tsList_DNA(1,subtsList_pDNA)',tsList_DNA(2,subtsList_pDNA)',...
                mList_pDNA,cList_pDNA)) = pDNA_TargetSites_Bound(sub2ind(size(pDNA_TargetSites_Bound),pList_pDNA,subtsList_pDNA,mList_pDNA,cList_pDNA));
            c_TargetSites_Bound(sub2ind(size(c_TargetSites_Bound),...
                pList_cDNA,tsList_DNA(1,subtsList_cDNA)',tsList_DNA(2,subtsList_cDNA)',...
                mList_cDNA,cList_cDNA)) = cDNA_TargetSites_Bound(sub2ind(size(cDNA_TargetSites_Bound),pList_cDNA,subtsList_cDNA,mList_cDNA,cList_cDNA));
        end
    case 1
        p_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        c_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        if (~isempty(Js_RNA(Pset)))
            p_TargetSites_Bound(:,Js_RNA(Pset),Js_Sites(Pset),:,:) = pRNA_TargetSites_Bound;
            c_TargetSites_Bound(:,Js_RNA(Pset),Js_Sites(Pset),:,:) = cRNA_TargetSites_Bound;
        end
        if (~isempty(Js_DNA(Pset)))
            p_TargetSites_Bound(:,Js_DNA(Pset),Js_Sites(Pset),:,:) = pDNA_TargetSites_Bound;
            c_TargetSites_Bound(:,Js_DNA(Pset),Js_Sites(Pset),:,:) = cDNA_TargetSites_Bound;
        end
    case 2
        p_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Tvec) length(Dvec) length(Cvec)],0);
        c_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Tvec) length(Dvec) length(Cvec)],0);
        if (~isempty(Js_RNA(Pset)))
            p_TargetSites_Bound(:,Js_RNA(Pset),Js_Sites(Pset),:,:,:,:,:) = pRNA_TargetSites_Bound;
            c_TargetSites_Bound(:,Js_RNA(Pset),Js_Sites(Pset),:,:,:,:,:) = cRNA_TargetSites_Bound;
        end
        if (~isempty(Js_DNA(Pset)))
            p_TargetSites_Bound(:,Js_DNA(Pset),Js_Sites(Pset),:,:,:,:,:) = pDNA_TargetSites_Bound;
            c_TargetSites_Bound(:,Js_DNA(Pset),Js_Sites(Pset),:,:,:,:,:) = cDNA_TargetSites_Bound;
        end
    case 3
        p_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        c_TargetSites_Bound = ndSparse.build([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3) length(Mvec) length(Cvec)],0);
        if (~isempty(Js_RNA(Pset)))
            [pList_pRNA,subtsList_pRNA,mList_pRNA,cList_pRNA] = ind2sub(size(pRNA_TargetSites_Bound),find(pRNA_TargetSites_Bound>0));
            [pList_cRNA,subtsList_cRNA,mList_cRNA,cList_cRNA] = ind2sub(size(cRNA_TargetSites_Bound),find(cRNA_TargetSites_Bound>0));
            p_TargetSites_Bound(sub2ind(size(p_TargetSites_Bound),ptsList_RNA(1,subtsList_pRNA)',ptsList_RNA(2,subtsList_pRNA)',ptsList_RNA(3,subtsList_pRNA)',...
                mList_pRNA,cList_pRNA)) = pRNA_TargetSites_Bound(sub2ind(size(pRNA_TargetSites_Bound),pList_pRNA,subtsList_pRNA,mList_pRNA,cList_pRNA));
            c_TargetSites_Bound(sub2ind(size(c_TargetSites_Bound),...
                ptsList_RNA(1,subtsList_cRNA)',ptsList_RNA(2,subtsList_cRNA)',ptsList_RNA(3,subtsList_cRNA)',...
                mList_cRNA,cList_cRNA)) = cRNA_TargetSites_Bound(sub2ind(size(cRNA_TargetSites_Bound),pList_cRNA,subtsList_cRNA,mList_cRNA,cList_cRNA));
        end
        if (~isempty(Js_DNA(Pset)))
            [pList_pDNA,subtsList_pDNA,mList_pDNA,cList_pDNA] = ind2sub(size(pDNA_TargetSites_Bound),find(pDNA_TargetSites_Bound>0));
            [pList_cDNA,subtsList_cDNA,mList_cDNA,cList_cDNA] = ind2sub(size(cDNA_TargetSites_Bound),find(cDNA_TargetSites_Bound>0));
            p_TargetSites_Bound(sub2ind(size(p_TargetSites_Bound),...
                ptsList_DNA(1,subtsList_pDNA)',ptsList_DNA(2,subtsList_pDNA)',ptsList_DNA(3,subtsList_pDNA)',...
                mList_pDNA,cList_pDNA)) = pDNA_TargetSites_Bound(sub2ind(size(pDNA_TargetSites_Bound),pList_pDNA,subtsList_pDNA,mList_pDNA,cList_pDNA));
            c_TargetSites_Bound(sub2ind(size(c_TargetSites_Bound),...
                ptsList_DNA(1,subtsList_cDNA)',ptsList_DNA(2,subtsList_cDNA)',ptsList_DNA(3,subtsList_cDNA)',...
                mList_cDNA,cList_cDNA)) = cDNA_TargetSites_Bound(sub2ind(size(cDNA_TargetSites_Bound),pList_cDNA,subtsList_cDNA,mList_cDNA,cList_cDNA));
        end
end
p_TargetSites_Bound(isnan(p_TargetSites_Bound)) = 0;
c_TargetSites_Bound(isnan(c_TargetSites_Bound)) = 0;
%different for multi-weave and split or probes having any number of labels
switch ModelSolverFunctions.solverType
    case 0
        if (length(Pset)>1)
            pAnyBindSiteCM0 = squeeze(sum(squeeze(p_TargetSites_Bound(:,:,Sx,m,:)),1));
        else
            pAnyBindSiteCM0 = squeeze(p_TargetSites_Bound(:,:,Sx,m,:));
        end
    case 1
        if (length(Pset)>1)
            pAnyBindSiteCM0 = squeeze(sum(squeeze(p_TargetSites_Bound(:,:,Sx,m,:)),1));
        else
            pAnyBindSiteCM0 = squeeze(p_TargetSites_Bound(:,:,Sx,m,:));
        end
    case 2
        if (length(Pset)>1)
            pAnyBindSiteCM0 = squeeze(sum(squeeze(p_TargetSites_Bound(:,:,Sx,m,t,d,:)),1));
        else
            pAnyBindSiteCM0 = squeeze(p_TargetSites_Bound(:,:,Sx,m,t,d,:));
        end
    case 3
        if (length(Pset)>1)
            pAnyBindSiteCM0 = squeeze(sum(squeeze(p_TargetSites_Bound(:,:,Sx,m,:)),1));
        else
            pAnyBindSiteCM0 = squeeze(p_TargetSites_Bound(:,:,Sx,m,:));
        end
end
pAnyBindSiteCM0(pAnyBindSiteCM0>1) = 1;
tHit = find(squeeze(sum(sum(pAnyBindSiteCM0,2),3))>0);
pON_IDs = ismember(tHit,ON_IDs_specific);
pOFF_IDs = ismember(tHit,OFF_IDs);
pON_IDs_other = ismember(tHit,setdiff(ON_IDs_agnostic,ON_IDs_specific));
if (~isempty(tHit))
    Pt_ModelCellVector = F_DiscretePossionBinomialMultiCell(pAnyBindSiteCM0(tHit,:,:));
    Ct = permute(repmat(nExpressionMatrix(tHit,Cvec),[1 1 size(Pt_ModelCellVector,2)]),[1 3 2]).*Pt_ModelCellVector;
    CtON_specific = squeeze(sum(Ct(pON_IDs,:,:),1,'omitnan'));
    CtON_other = squeeze(sum(Ct(pON_IDs_other,:,:),1,'omitnan'));
    CtOFF = squeeze(sum(Ct(pOFF_IDs,:,:),1,'omitnan'));
    CtN = permute(CATnWrapper({CtON_specific,CtON_other,CtOFF},3),[3 1 2]);
end
end