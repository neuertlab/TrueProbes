function [Ns_Config,Nc_Config,Js_RNA,Js_DNA,Js_Sites,ModelSolvers] = A_ModelSolverWrapper_V5(probes,Pset,settings,DoesProbeBindSite,DNA_IDs,NonDNA_IDs,dCp_mod,dHeq_mod,dSeq_mod,Nbp_mod,GCFraction_mod,dCp_Complement,dSeq_Complement,dHeq_Complement,Nbp_Complement,GCFraction_Complement)
%% This function generates the matrices and tensors for solving probe binding equilibrium and
%fix bug with spfun where true DG==0 gets turned into K=0 instead of K=1.
%if in temperature regime where DG==0, use logsumexp and

% evaluating probabilities that probes bind targets at any binding sites.



% hasPair = PairQ ~= 0;
%
% Aopp = ones(size(A));
% Aopp(hasPair) = A(PairQ(hasPair));
% HasPairQ = PairQ ~= 0;
%
% PairIndexQ = PairQ;
% PairIndexQ(~HasPairQ) = find(~HasPairQ);

% sub_base_lind = ...
%  @(pf,T,Tref,p,qrlist_paired,m,c,Dnat,conditions) ...
%  sum( ...
%    repmat( ...
%      Keq_mod_lind( ...
%        T,Tref,p,qrlist_paired,m,Dnat,conditions), ...
%      [1 1 1 length(c)]) .* ...
%    permute( ...
%      repmat(pf,[1 1 1 length(qrlist_paired(1,:))]), ...
%      [1 4 2 3]), ...
%    1);
% qrlist_paired(1,:) = target
% qrlist_paired(2,:) = new site
%
% qrlist_opp = qrlist_paired;
%
% r = qrlist_paired(2,:);
%
% hasPair = Pair_New(r) ~= 0;
%
% rOpp = r;
% rOpp(hasPair) = Pair_New(r(hasPair));
%
% % qrlist_opp(2,:) = rOpp;
% sub_s = sub_base_lind( ...
%     pf,T,Tref,p,qrlist_paired,m,c,Dnat,conditions);
%
% sub_o_raw = sub_base_lind( ...
%     pf,T,Tref,p,qrlist_opp,m,c,Dnat,conditions);
% sub_o = sub_o_raw .* reshape(hasPair,...);

% sub_o = zeros(size(sub_s),'like',sub_s);
%
% hasPair = ...;
%
% sub_o(:,hasPair,:,:,:) = ...
%     sub_base_lind( ...
%         pf,T,Tref,p,...
%         qrlist_opp(:,hasPair),...
%         m,c,Dnat,conditions);


% PairSite(T,S0) = S1;
% PairSite(T,S1) = S0;
%
% HasPairSite(T,S0) = true;
% HasPairSite(T,S1) = true;

%
% DoesProbeBindSite( ...
%     P_JS_indx( ...
%         DoesProbeBindSite,...
%         p,...
%         qrlist_paired(1,:),...
%         qrlist_paired(2,:)))


% Nq = size(DoesProbeBindSite,2);
% Nr = size(DoesProbeBindSite,3);
%
% TS_indx = @(q,r) ...
%     reshape(q + (r-1)*Nq,[],1);
%
% [Qgrid,Rgrid] = ndgrid(q,r);
%
% PairSub = PairSite(q,r);
% HasPair = PairSub ~= 0;
%
% PairSafe = PairSub;
% PairSafe(~HasPair) = uint32(Rgrid(~HasPair));
%
% TS_current = TS_indx(Qgrid,Rgrid);
% TS_pair    = TS_indx(Qgrid,PairSafe);
%
% TS_current(k)  <-> (Target, current site)
% TS_pair(k)     <-> (same Target, opposite site)
%
% lind/superlind:
%     explicit [T;S] list
%
% sc/full:
%     Cartesian T_List × S_List
%
% [Qgrid,Rgrid] = ndgrid(q,r);
%
% PairSub = PairSite(q,r);
% HasPair = PairSub ~= 0;
%
% PairSafe = PairSub;
% PairSafe(~HasPair) = uint32(Rgrid(~HasPair));
%
% qr_current = [
%     Qgrid(:).'
%     Rgrid(:).'
% ];
%
% qr_opposite = [
%     Qgrid(:).'
%     double(PairSafe(:)).'
% ];

% pairS = PairSite( ...
%     sub2ind(size(PairSite), ...
%             qrlist(1,:),qrlist(2,:)));


R = 0.001987204259;%gas constant [Energy Kcal/mol K
spfunction = @(x) sqrt(x+1)-1;
settings.EquilibriumThermodynamic_MainPars = {'src/thirdparty/VarGibbs-4.1/P-BS86.par',...
    'src/thirdparty/VarGibbs-4.1/AOP-SL96.par',...
    'src/thirdparty/VarGibbs-4.1/AOP-SL98.par',...
    'src/thirdparty/VarGibbs-4.1/P-SG96.par',...
    'src/thirdparty/VarGibbs-4.1/P-SL04.par',...
    'src/thirdparty/VarGibbs-4.1/P-AL97.par',...
    'src/thirdparty/VarGibbs-4.1/AOP-RJ21KE.par',...
    'src/thirdparty/VarGibbs-4.1/AOP-OW04-69.par'};
settings.EquilibriumThermodynamic_Additional_Pars = {[],[],...
    [],...
    [],...
    [],...
    [],... %{'src/thirdparty/VarGibbs-4.1/P-AL98.par' 'src/thirdparty/VarGibbs-4.1/P-AL98B.par' 'src/thirdparty/VarGibbs-4.1/P-AL98C.par'},...
    [],...
    {'src/thirdparty/VarGibbs-4.1/AOP-MM-60.par'}};
settings.EquilibriumThermodynamic_ModelNames = {'Bres86','Sant96','Sant98','Sugi96','Sant04','Allawi97','Rejali21','Martins24'};
settings.AssociationThermodynamic_ModelNames = {'Rejali21'};
settings.AssociationThermodynamic_MainPars = {'src/thirdparty/VarGibbs-4.1/AOP-RJ21KA.par'};
settings.DisassociationThermodynamic_ModelNames = {'Rejali21'};
settings.DisassociationThermodynamic_MainPars = {'src/thirdparty/VarGibbs-4.1/AOP-RJ21KD.par'};
settings.EquilibriumHeatCapacity_ModelNames = 'Rissone25';
settings.EquilibriumHeatCapacity_ModelPars = 'src/thirdparty/VarGibbs-4.1/AOP-PR25.par';
settings.AssociationHeatCapacity_ModelNames = {};
settings.AssociationHeatCapacity_ModelPars = {};
settings.DisassociationHeatCapacity_ModelNames = {};
settings.DisassociationHeatCapacity_ModelPars = {};

numP = size(probes,1);
nP = length(Pset);
GLobal_to_Local = zeros(1,numP);
GLobal_to_Local(Pset) = 1:nP;
[~,dHs_eq,dSs_eq,~,~,~,~,dCps_eq,Nbps_eq,GCFractions_eq,...
    ~,dHd_eq,dSd_eq,~,~,~,~,dCpd_eq,Nbpd_eq,GCFractiond_eq,Ns,Nc,~,~] = A_JH_GenerateSecondaryStructureInfo_V3(probes,Pset,settings);
% Ns_val = ndSparse.build([numP,max(Ns(:))]);
% Nc_val = ndSparse.build([numP,numP,max(Nc(:))]);
% for i=1:length(Pset)
%     if (Ns(i)>0)
%         Ns_val(Pset(i),1:Ns(i)) = 1;
%     end
%     for j = 1:length(Pset)
%         if (Nc(i,j)>0)
%             Nc_val(Pset(i),Pset(j),1:Nc(i,j)) = 1;
%         end
%     end
% end



Ns_linear = [repelem(Pset(:),Ns) (1:sum(Ns)).' - repelem([0, cumsum(Ns(1:end-1))].', Ns)];
nR_Self = size(Ns_linear, 1);
Ns_val = ndSparse.build(Ns_linear,ones([sum(Ns(:)) 1]),[numP,max(Ns(:))]);
Ns_Config = size(Ns_val,2);
pnList_Self = sortrows(Ns_linear,2)';
pnList_SelfLocal = [GLobal_to_Local(pnList_Self(1,:)); pnList_Self(2,:)];

Nc_linear = CATnWrapper(arrayfun(@(i) [repelem(Pset(:),Nc(i,:)) Pset(i)*ones([sum(Nc(i,:)) 1])  (1:sum(Nc(i,:))).' - repelem([0, cumsum(Nc(i,1:end-1))].', Nc(i,:))],1:numel(Pset),'Un',0),1);
nR_Cross = size(Nc_linear, 1);
Nc_val = ndSparse.build(Nc_linear,ones([sum(Nc(:)) 1]),[numP,numP,max(Nc(:))]);             
Nc_Config = size(Nc_val,3);
pqnList_Cross = sortrows(Nc_linear,3)';
pqnList_CrossLocal = [GLobal_to_Local(pqnList_Cross(1,:)); GLobal_to_Local(pqnList_Cross(2,:)); pqnList_Cross(3,:)];
alpha_linear = unique(Nc_linear(Nc_linear(:,1) == Nc_linear(:,2),1:2),'rows','stable');
C_alpha_sparse = ndSparse.build(alpha_linear,ones([size(alpha_linear,1) 1]),[numP numP]);

DoesTargetHaveSite = ndSparse(double(sum(DoesProbeBindSite,1)>0));
Js = @(x) find(sum(squeeze(sum(DoesProbeBindSite(x,:,:),1)),2)>0);
Js_Sites = @(x) find(sum(sum(DoesProbeBindSite(x,Js(x),:),1),2)>0);
Js_RNA = @(x)NonDNA_IDs(ismember(NonDNA_IDs,Js(x)));
Js_DNA = @(x)DNA_IDs(ismember(DNA_IDs,Js(x)));
Js_TargetGroup= @(x,TargetGroup)TargetGroup(ismember(TargetGroup,Js(x)));
Js_Sites_RNA = @(x) find(sum(sum(DoesProbeBindSite(x,Js_RNA(x),:),1),2)>0);
Js_Sites_DNA = @(x) find(sum(sum(DoesProbeBindSite(x,Js_DNA(x),:),1),2)>0);
Js_Sites_TargetGroup = @(x,TargetGroup) find(sum(sum(DoesProbeBindSite(x,Js_TargetGroup(x,TargetGroup),:),1),2)>0);

if (~isempty(Js_RNA(Pset)))
Sites_List = Js_Sites(Pset);
Target_List_RNA = Js_RNA(Pset);
Target_List_DNA = Js_DNA(Pset);
[pList_RNA,tList_RNA,sList_RNA] = ind2sub(size(DoesProbeBindSite(Pset,Target_List_RNA,Sites_List)),find(DoesProbeBindSite(Pset,Target_List_RNA,Sites_List)));
pList_RNA = Pset(pList_RNA);
tList_RNA = Target_List_RNA(tList_RNA);
sList_RNA = Sites_List(sList_RNA);
tsList_RNA = unique([reshape(tList_RNA,1,[]); reshape(sList_RNA,1,[])]','rows','stable')';
ptsList_RNA = unique([reshape(pList_RNA,1,[]); reshape(tList_RNA,1,[]); reshape(sList_RNA,1,[])]','rows','stable')';

p_pts_edge_eventsRNA = sparse(length(unique(ptsList_RNA(1,:))),size(ptsList_RNA,2));
[~,pts_edge_eventsRNA_p] = ismember(ptsList_RNA(1,:), unique(ptsList_RNA(1,:)));
pts_edge_eventsRNA_pidx = sub2ind(size(p_pts_edge_eventsRNA),pts_edge_eventsRNA_p,1:length(pts_edge_eventsRNA_p));
p_pts_edge_eventsRNA(pts_edge_eventsRNA_pidx) = 1; clear pts_edge_eventsRNA_pidx

ts_pts_edge_eventsRNA = sparse(size(unique(ptsList_RNA(2:3,:)','rows','stable'),1),size(ptsList_RNA,2));
[~,pts_edge_eventsRNA_ts] = ismember(ptsList_RNA(2:3,:)',unique(ptsList_RNA(2:3,:)','rows','stable'),'rows');
pts_edge_eventsRNA_tsidx = sub2ind(size(ts_pts_edge_eventsRNA),reshape(pts_edge_eventsRNA_ts,1,[]),1:length(pts_edge_eventsRNA_ts));
ts_pts_edge_eventsRNA(pts_edge_eventsRNA_tsidx) = 1; clear pts_edge_eventsRNA_ts pts_edge_eventsRNA_tsidx

ts_by_unRNA = arrayfun(@(x) find(ts_pts_edge_eventsRNA(x,:)==1,1),1:size(ts_pts_edge_eventsRNA,1));
reshapeFactorRNA = permute(ndSparse(p_pts_edge_eventsRNA,[size(p_pts_edge_eventsRNA,1) 1 size(p_pts_edge_eventsRNA,2)]).*...
    ndSparse(ts_pts_edge_eventsRNA,[1  size(ts_pts_edge_eventsRNA,1) size(ts_pts_edge_eventsRNA,2)]),[3 1 2]);

else
tsList_RNA = [];
ptsList_RNA = [];
p_pts_edge_eventsRNA = [];
ts_pts_edge_eventsRNA = [];
ts_by_unRNA = [];
reshapeFactorRNA = [];
end

if (~isempty(Js_DNA(Pset)))
[pList_DNA,tList_DNA,sList_DNA] = ind2sub(size(DoesProbeBindSite(Pset,Target_List_DNA,Sites_List)),find(DoesProbeBindSite(Pset,Target_List_DNA,Sites_List)));
pList_DNA = Pset(pList_DNA);
tList_DNA = Target_List_DNA(tList_DNA);
sList_DNA = Sites_List(sList_DNA);
tsList_DNA = unique([reshape(tList_DNA,1,[]); reshape(sList_DNA,1,[])]','rows','stable')';
ptsList_DNA = unique([reshape(pList_DNA,1,[]); reshape(tList_DNA,1,[]); reshape(sList_DNA,1,[])]','rows','stable')';

p_pts_edge_eventsDNA = sparse(length(unique(ptsList_DNA(1,:))),size(ptsList_DNA,2));
[~,pts_edge_eventsDNA_p] = ismember(ptsList_DNA(1,:), unique(ptsList_DNA(1,:)));
pts_edge_eventsDNA_pidx = sub2ind(size(p_pts_edge_eventsDNA),pts_edge_eventsDNA_p,1:length(pts_edge_eventsDNA_p));
p_pts_edge_eventsDNA(pts_edge_eventsDNA_pidx) = 1; clear pts_edge_eventsDNA_pidx pts_edge_eventsDNA_p  
ts_pts_edge_eventsDNA = sparse(size(unique(ptsList_DNA(2:3,:)','rows','stable'),1),size(ptsList_DNA,2));
[~,pts_edge_eventsDNA_ts] = ismember(ptsList_DNA(2:3,:)',unique(ptsList_DNA(2:3,:)','rows','stable'),'rows');
pts_edge_eventsDNA_tsidx = sub2ind(size(ts_pts_edge_eventsDNA),reshape(pts_edge_eventsDNA_ts,1,[]),1:length(pts_edge_eventsDNA_ts));
ts_pts_edge_eventsDNA(pts_edge_eventsDNA_tsidx) = 1; clear pts_edge_eventsDNA_ts pts_edge_eventsDNA_tsidx
ts_by_unDNA = arrayfun(@(x) find(ts_pts_edge_eventsDNA(x,:)==1,1),1:size(ts_pts_edge_eventsDNA,1));
reshapeFactorDNA = permute(ndSparse(p_pts_edge_eventsDNA,[size(p_pts_edge_eventsDNA,1) 1 size(p_pts_edge_eventsDNA,2)]).*ndSparse(ts_pts_edge_eventsDNA,[1  size(ts_pts_edge_eventsDNA,1) size(ts_pts_edge_eventsDNA,2)]),[3 1 2]);
else
tsList_DNA = [];
ptsList_DNA = [];
p_pts_edge_eventsDNA = [];
ts_pts_edge_eventsDNA = [];
ts_by_unDNA = [];
reshapeFactorDNA = [];
end

state = struct();
state.nP = nP;
state.Stride = struct();
state.Stride.S = struct();
state.Stride.S.dH = numel(dHs_eq)/size(dHs_eq,ndims(dHs_eq));
state.Stride.S.dS = numel(dSs_eq)/size(dSs_eq,ndims(dSs_eq));
state.Stride.S.dCp = numel(dCps_eq)/size(dCps_eq,ndims(dCps_eq));
state.S = struct();
state.S.Existence = Ns_val;
state.S.maxConfiguration = Ns_Config;
state.S.numEvents = nR_Self;
state.S.ListGlobal = pnList_Self;
state.S.ListLocal = pnList_SelfLocal;
state.S.eventProbeConfiguration_idx.Global = sub2ind(size(Ns_val),pnList_Self(1,:),pnList_Self(2,:));
state.S.eventProbeConfiguration_idx.Local = sub2ind(size(Ns_val(Pset,:)),pnList_SelfLocal(1,:),pnList_SelfLocal(2,:));
state.S.eventProbe_idx.Global = sub2ind([numP 1],pnList_Self(1,:));
state.S.eventProbe_idx.Local = sub2ind([nP 1],pnList_SelfLocal(1,:));
state.S.Gglobal = sparse(state.S.eventProbe_idx.Global(:), 1:nR_Self, 1, numP, nR_Self);
state.S.Glocal = sparse(state.S.eventProbe_idx.Local(:), 1:nR_Self, 1, nP, nR_Self);
state.S.Multiplicity.Local = Ns_val(state.S.eventProbeConfiguration_idx.Local(:));
state.Stride.C = struct();
state.Stride.C.dH = numel(dHd_eq)/size(dHd_eq,ndims(dHd_eq));
state.Stride.C.dS = numel(dSd_eq)/size(dSd_eq,ndims(dSd_eq));
state.Stride.C.dCp = numel(dCpd_eq)/size(dCpd_eq,ndims(dCpd_eq));
state.C = struct();
state.C.Existence = Nc_val;
state.C.maxConfiguration = Nc_Config;
state.C.numEvents = nR_Cross;
state.C.ListGlobal = pqnList_Cross;
state.C.ListLocal = pqnList_CrossLocal;
state.C.eventProbeConfiguration_idx.Global = sub2ind(size(Nc_val),pqnList_Cross(1,:),pqnList_Cross(2,:),pqnList_Cross(3,:));
state.C.eventProbeProbe_idx.Global = sub2ind([numP,numP],pqnList_Cross(1,:),pqnList_Cross(2,:));
state.C.eventProbeProbe_idx.Local = sub2ind([nP,nP],pqnList_CrossLocal(1,:),pqnList_CrossLocal(2,:));
state.C.Gglobal = sparse(state.C.eventProbeProbe_idx.Global(:), 1:nR_Cross, 1, numP^2, nR_Cross);
state.C.Glocal = sparse(state.C.eventProbeProbe_idx.Local(:), 1:nR_Cross, 1, nP^2, nR_Cross);
state.C.Multiplicity.Local = (1+C_alpha_sparse(state.C.eventProbeProbe_idx.Global(:))).*Nc_val(state.C.eventProbeConfiguration_idx.Global(:));

lin = find(DoesProbeBindSite(Pset,:,:));
[p_idx, t_idx, s_idx] = ind2sub([length(Pset) size(DoesProbeBindSite,2) size(DoesProbeBindSite,3)],lin);

ProbeTarget.numEvents = numel(p_idx);
ProbeTarget.numTargets = size(DoesProbeBindSite,2);
ProbeTarget.pts_List = [Pset(p_idx(:)); t_idx(:).'; s_idx(:).'];
ProbeTarget.EventProbe_Global = Pset(p_idx(:));
ProbeTarget.EventProbe_Local = p_idx(:);
ProbeTarget.EventTarget = t_idx(:);
ProbeTarget.EventSite = s_idx(:);
ProbeTarget.TargetToEvent = sparse((1:ProbeTarget.numEvents).',ProbeTarget.EventTarget,1,ProbeTarget.numEvents,ProbeTarget.numTargets);
ProbeTarget.activeTargets = @(Expression,SelectedCells) any(Expression(:,SelectedCells)>0,2);
ProbeTarget.activeEvent = @(activeTargets) activeTargets(ProbeTarget.EventTarget);
ProbeTarget.activeEventIdxAnon = @(activeTargets) activeTargets(ProbeTarget.EventTarget);
ProbeTarget.activeEventIdxFcn = @(Expression,SelectedCells) find(any(Expression(ProbeTarget.EventTarget,SelectedCells)>0,2));
ProbeTarget.active_pts_ListFcn = @(Expression,SelectedCells) ProbeTarget.pts_List(:,ProbeTarget.activeEventIdxFcn(Expression,SelectedCells));
[ProbeIDs,~,eventProbe] = unique(ProbeTarget.pts_List(1,:).','stable');
[TargetSiteIDs,~,eventTS] = unique(ProbeTarget.pts_List(2:3,:).','rows','stable');
nEvents = size(ProbeTarget.pts_List,2);
nProbes = numel(ProbeIDs);
nTS = size(TargetSiteIDs,1);
eventPair = sub2ind([nProbes,nTS],eventProbe,eventTS);
Gprobe = sparse(eventProbe,1:nEvents,1,nProbes,nEvents);
Gts = sparse(eventTS,1:nEvents,1,nTS,nEvents);
Gpair = sparse(eventPair, 1:nEvents,1, nProbes*nTS, nEvents);
reshapeFactorG = permute(ndSparse(Gprobe,[nProbes 1 nEvents]).*ndSparse(Gts,[1 nTS nEvents]),[3 1 2]);
ProbeTarget.Gprobe = Gprobe; clear Gprobe
ProbeTarget.Gts = Gts; clear Gts
ProbeTarget.Gpair = Gpair; clear Gpair
ProbeTarget.reshapeFactorG = reshapeFactorG; clear reshapeFactorG
state.PTS = ProbeTarget; clear ProbeTarget
%Vpair = Gpair*Vevent;
%Vpair = reshape(Vpair,nProbes,nTS,[]);
%sub2ind([nP,nP],pqnList_CrossLocal(1,:),pqnList_CrossLocal(2,:));
% Model.PTS.RNA.List
% Model.PTS.RNA.EventProbe
% Model.PTS.RNA.EventTarget
% Model.PTS.RNA.EventSite
% Model.PTS.RNA.Gprobe
% Model.PTS.RNA.Gts
% Model.PTS.RNA.Gpair
% 
% 
% activeTarget = any(Expression(:,SelectedCells)>0,2);
% activeEvent = activeTarget(Model.PTS.RNA.EventTarget);
% eventIdx = find(activeEvent);
% GtsActive = Model.PTS.RNA.Gts(:,eventIdx);
% GpairActive = Model.PTS.RNA.Gpair(:,eventIdx);

state.Stride.PTS.dH = numel(dHeq_mod)/size(dHeq_mod,ndims(dHeq_mod));
state.Stride.PTS.dS = numel(dSeq_mod)/size(dSeq_mod,ndims(dSeq_mod));
state.Stride.PTS.dCp = numel(dCp_mod)/size(dCp_mod,ndims(dCp_mod));
state.Stride.PTC.dH = numel(dHeq_Complement)/size(dHeq_Complement,ndims(dHeq_Complement));
state.Stride.PTC.dS = numel(dSeq_Complement)/size(dSeq_Complement,ndims(dSeq_Complement));
state.Stride.PTC.dCp = numel(dCp_Complement)/size(dCp_Complement,ndims(dCp_Complement));


% Kevent   % [nEvents x nConditions]
% pf       % [nProbes x nConditions]
% Btotal   % [nTargetSites x nConditions]
% % Gather free probe concentration for every event.
% pfEvent = pf(eventProbe,:);
% % Event binding activity.
% W.activity = Kevent .* pfEvent;
% % Sum competing event activities by target site.
% W.partition = 1 + Gts*W.activity;
% % Analytically compute free target-site concentrations.
% W.Bfree = Btotal ./ W.partition;
% % Gather free target-site concentration for each event.
% W.BfreeEvent = W.Bfree(eventTS,:);
% % Compute complex concentrations.
% W.complex = W.activity .* W.BfreeEvent;
% % Aggregate probe-bound concentration.
% W.boundProbe = Gprobe*W.complex;
% sub_base = Gts * (Kevent .* pfEvent);
% sub_RNA = ExpressionTS ./ (1 + sub_base);
% W.bindingCoefficient = Gprobe * (Kevent .* W.BfreeEvent);
% W.boundProbe = pf .* W.bindingCoefficient;


% 
% 
% H.DNA.SiteCompetition = @(pf,Kprobe,Map) ...
%     ...;
% 
% H.DNA.ComplementCorrection = ...
%     @(Kcomplement,SiteCompetition,Expression,Env) ...;
% 
% H.DNA.FreeTarget = ...
%     @(Expression,ComplementCorrection,SiteCompetition) ...;
% 
% H.DNA.BindingCoefficient = ...
%     @(Kprobe,FreeTarget,Map) ...;
% 
% W.DNA.SiteCompetition = ...
%     H.DNA.SiteCompetition( ...
%         pf,W.DNA.Kprobe,Map);
% 
% W.DNA.ComplementCorrection = ...
%     H.DNA.ComplementCorrection( ...
%         W.DNA.Kcomplement, ...
%         W.DNA.SiteCompetition, ...
%         Expression,Env);
% 
% W.DNA.FreeTarget = ...
%     H.DNA.FreeTarget( ...
%         Expression, ...
%         W.DNA.ComplementCorrection, ...
%         W.DNA.SiteCompetition);
% 
% W.DNA.BindingCoefficient = ...
%     H.DNA.BindingCoefficient( ...
%         W.DNA.Kprobe, ...
%         W.DNA.FreeTarget,Map);


% pf = reshape(pf,nProbes,[]);
% Kevent = reshape(Kevent,nEvents,[]);
% ExpressionTS = reshape(ExpressionTS,nTS,[]);
% 


PS_indx = @(V,a,b) reshape(a + (b-1)*size(V,1),[],1);
P_S_indx = @(V,a,b,c) reshape(a,[],1) + (b-1)*size(V,1);
PJS_indx = @(V,a,b,c) reshape(a + (b-1)*size(V,1) +(c-1)*size(V,1)*size(V,2),[],1);
P_JS_indx = @(V,a,b,c) reshape(a,[],1) + (b-1)*size(V,1) +(c-1)*size(V,1)*size(V,2);
JS_M_indx = @(V,a,b,c) reshape(a+ (b-1)*size(V,1),[],1) +(c-1)*size(V,1)*size(V,2);
P_J_S_indx = @(V,a,b,c) reshape(a,[],1) + (b-1)*size(V,1)+reshape((c-1)*size(V,1)*size(V,2), [ones(1,ndims(V)-1) length(c)]);
P_JS_M_indx = @(V,a,b,c,d) reshape(a,[],1) + (b-1)*size(V,1)+(c-1)*size(V,1)*size(V,2) +reshape((d-1)*size(V,1)*size(V,2)*size(V,3), [ones(1,ndims(V)-2) length(d)]);
PJS_M_indx = @(V,a,b,c,d) reshape(a+(b-1)*size(V,1)+(c-1)*size(V,1)*size(V,2),[],1) + reshape((d-1)*size(V,1)*size(V,2)*size(V,3), [1 length(d)]);
PTSCM_indx = @(V,p,t,s,c,m) p + (t-1)*size(V,1)  + (s-1)*size(V,1)*size(V,2)  + (c-1)*size(V,1)*size(V,2)*size(V,3)  + (m-1)*size(V,1)*size(V,2)*size(V,3)*size(V,4);
PC_TS_M_indx = @(V,p,t,s,c,m) ...
    reshape( ...
        reshape(p(:),[],1) + ...
        reshape((c(:)-1)* ...
            size(V,1)*size(V,2)*size(V,3),1,[]), ...
        [],1) ...
    + reshape((t(:)-1)*size(V,1), ...
              1,[]) ...
    + reshape((s(:)-1)*size(V,1)*size(V,2), ...
              1,1,[]) ...
    + reshape((m(:)-1)* ...
        size(V,1)*size(V,2)*size(V,3)*size(V,4), ...
        1,1,1,[]);
PTSC_indx = @(V,p,t,s,c) ...
      p ...
    + (t-1)*size(V,1) ...
    + (s-1)*size(V,1)*size(V,2) ...
    + (c-1)*size(V,1)*size(V,2)*size(V,3);
PTSC_M_indx = @(V,p,t,s,c,m) ...
    reshape( ...
          p ...
        + (t-1)*size(V,1) ...
        + (s-1)*size(V,1)*size(V,2) ...
        + (c-1)*size(V,1)*size(V,2)*size(V,3), ...
        [],1) ...
    + (m-1)* ...
      size(V,1)*size(V,2)*size(V,3)*size(V,4);
PC_J_S_M_indx = @(V,a,b,c,d,e) reshape(a+(d-1)*size(V,1)*size(V,2)*size(V,3),[],1) + (b-1)*size(V,1) + ...
    reshape((c-1)*size(V,1)*size(V,2), [ones(1,ndims(V)-3) length(c)]) + ...
    reshape((e-1)*size(V,1)*size(V,2)*size(V,3)*size(V,4), [ones(1,ndims(V)-4) length(e)]);
PC_JS_M_indx = @(V,a,b,c,d,e) reshape(a+(d-1)*size(V,1)*size(V,2)*size(V,3),[],1) + (b-1)*size(V,1) + (c-1)*size(V,1)*size(V,2) + ...
    reshape((e-1)*size(V,1)*size(V,2)*size(V,3)*size(V,4), [ones(1,ndims(V)-2) length(e)]);








   % NTarget = double(max(New_to_Target));
   %                  NSite3  = double(max(New_Site_ID));
   %                  NOldMax = double(max(PreSplitSiteList));
   % 
   % 
   %                  idxNew = sub2ind([NTarget NSite3], double(New_to_Target(:)), double(New_Site_ID(:)));
   %                  %% New -> old physical site
   %                  NewToOld_TS = zeros(NTarget,NSite3,'uint32');
   %                  NewToOld_TS(idxNew) = New_to_Old;
   %                  %% Strand encoded by transformed site
   %                  NewStrand_TS = zeros(NTarget,NSite3,'uint8');
   %                  NewStrand_TS(idxNew) = New_Strand;
   %                  %% Structural opposite site
   %                  % 0 means there is no physical opposite-strand site.
   %                  Pair_TS = zeros(NTarget,NSite3,'uint32');
   %                  Pair_TS(idxNew) = Pair_New;
   %                  %% Which matrix positions are actual transformed sites?
   %                  SiteExists_TS = false(NTarget,NSite3);
   %                  SiteExists_TS(idxNew) = true;
   %                  %% Which actual sites have an opposite strand?
   %                  HasPair_TS = Pair_TS ~= 0;
   %                  PairSafe_TS = Pair_TS;
   %                  [~,Sgrid] = ndgrid(uint32(1:NTarget), uint32(1:NSite3));
   %                  unpaired = SiteExists_TS & ~HasPair_TS;
   %                  PairSafe_TS(unpaired) = Sgrid(unpaired);
   %                  CanonicalKey_TS = zeros(NTarget,NOldMax,'uint32');
   %                  idxCanonical = sub2ind([NTarget NOldMax], double(TargetList), double(PreSplitSiteList));
   %                  CanonicalKey_TS(idxCanonical) = uint32(1:Ncanonical);







% sz = [2, 3, 4, 5];
% S = ndSparse.sprand(sz, 0.1); 
% % Dimensions to sum over
% dimsToSum = [2, 3]; 
% % Keep the remaining dimensions
% allDims = 1:ndims(S);
% dimsToKeep = setdiff(allDims, dimsToSum);
% % 1. Permute dimensions to put the sum dimensions at the end
% S_perm = permute(S, [dimsToKeep, dimsToSum]);
% % 2. Calculate sizes for reshaping
% sz_perm = size(S_perm);
% numKeep = numel(dimsToKeep);
% % Collapse all trailing (summed) dimensions into one large dimension
% S_reshaped = reshape(S_perm, [sz_perm(1:numKeep), prod(sz_perm(numKeep+1:end))]);
% % 3. Sum over the last dimension which contains the combined target dimensions
% result = sum(S_reshaped, numKeep + 1);
% 
% result = sum(reshape(permute(S, [K, R]), [size(S, K), prod(size(S, R))]), numel(K) + 1);
%PairSafe_TS = Pair_TS;
% 
% [Tgrid,Sgrid] = ndgrid(uint32(1:NTarget), uint32(1:NSite3));
% 
% unpairedExisting = SiteExists_TS & ~HasPair_TS;
% 
% PairSafe_TS(unpairedExisting) = Sgrid(unpairedExisting);

%KC_pair = KC(... PairSafe ...);
%KC_pair = KC_pair .* HasPair;
%Uo_raw = sub_base(... PairSafe ...);
%Uo = Uo_raw .* HasPair;
%Ao = 1 + Uo;
% 
% qrlist_paired(1,:) = T;
% qrlist_paired(2,:) = S;
% linPair = sub2ind( ...
%     size(PairSafe_TS), ...
%     double(qrlist_paired(1,:)), ...
%     double(qrlist_paired(2,:)));
% 
% pairS = PairSafe_TS(linPair);
% hasPair = HasPair_TS(linPair);
% 
% qrlist_opposite = qrlist_paired;
% qrlist_opposite(2,:) = pairS;
% 
% pqrlist_opposite = pqrlist_paired;
% pqrlist_opposite(3,:) = pairS;
% 
% q = T_List;
% r = S_List;
% 
% pairS = PairSafe_TS(q,r);
% hasPair = HasPair_TS(q,r);



% cedge.iLocal = i_idx(:);
% cedge.jLocal = j_idx(:);
% cedge.iGlobal = Pset(i_idx(:));
% cedge.jGlobal = Pset(j_idx(:));
% cedge.ncfg = probe_N_Cross(sub2ind([N N], cedge.iGlobal, cedge.jGlobal));
% Ec = numel(cedge.iLocal);
% cedge.alpha = ones(Ec,1);
% cedge.alpha(cedge.iLocal==cedge.jLocal) = 2;
% % Reshape ndSparse to 2D (events x Mfull)
% dH2  = reshape(dHd_eq,  [], size(dHd_eq,4));
% dCp2 = reshape(dCpd_eq, [], size(dCpd_eq,4));
% dS2  = reshape(dSd_eq,  [], size(dSd_eq,4));
% M  = numel(mList);
% TT = numel(Tlist);
% % Precompute transforms
% dT    = reshape(Tlist - Tref, 1, 1, TT);
% logTR = reshape(log(Tlist./Tref), 1, 1, TT);
% invRT = reshape(1./(R*Tlist), 1, 1, TT);
% % Evaluate C_edge [Ec x M x TT] (precompute once)
% C_edge = zeros(Ec, M, TT);
%
% ncfg_vals = unique(cedge.ncfg);
% sz123 = [size(dHd_eq,1) size(dHd_eq,2) size(dHd_eq,3)]; % [N N NcfgMax]
%
% for kk = 1:numel(ncfg_vals)
%     ncfg = ncfg_vals(kk);
%     eIdx = find(cedge.ncfg == ncfg);
%     ii = cedge.iGlobal(eIdx);
%     jj = cedge.jGlobal(eIdx);

%probe,config,model,temp,dilution,cell-line
% dGeq = dHeq-(T+Dnat)*(dSeq+SaltCorr_dS) + fCp.*dCpeq;
% Keq = exp(-dGeq/(R*T));
% dGeq_SR = dHeq_SR + abs(T+Dnat)*dSeq_SR + abs(fCp)*dCpeq_SR;
% dGeq_Var = dHeq_Var + abs(T+Dnat)^2.*dSeq_Var+ fCp.^2*dCpeq_Var;
% Keq_SR = (Keq/(R*T)).*dGeq_SR;
% Keq_Var = (Keq/(R*T)).^2.*dGeq_Var;
% (Keq/(R*T)).^n.*[Un.dH+abs(T+Dnat).^m*Un.dS + abs(fCp).^m*Un.dCp]
% (Keq/(R*T)).^n.*[Un.dH+abs(T+Dnat).^m*Un.dS + abs(fCp).^m*Un.dCp]



fCp = @(T,Tr,Dnat) abs(T+Dnat-Tr-(T+Dnat)*log((T+Dnat)/Tr));
fdS = @(T,Dnat) abs(T+Dnat);

DH_State = @(a,m,Nbp,Salt,SaltRef) 0*Nbp(a).*log(Salt./SaltRef(m));
DS_State = @(a,m,Nbp,Salt,SaltRef) 0.000368*Nbp(a).*log(Salt./SaltRef(m));

DH_eq_State = @(T,Dnat,a,m,dH,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta) ...
    dH(a+(m-1)*Beta.dH) + useCp*dCp(a+(m-1)*Beta.dCp).*(T+Dnat-Tref) + DH_State(a,m,Nbp,Salt,SaltRef);
DS_eq_State = @(T,Dnat,a,m,dS,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta) ...
    dS(a+(m-1)*Beta.dS) + useCp*dCp(a+(m-1)*Beta.dCp).*log((T+Dnat)/Tref) + DS_State(a,m,Nbp,Salt,SaltRef);
K_State_Split = @(T,Dnat,a,m,dH,dS,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta) spfun(@exp,...
    -DH_eq_State(T,Dnat,a(:),m(:).',dH,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta)./(R*T)...
    +(1+Dnat/T).*DS_eq_State(T,Dnat,a(:),m(:).',dS,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta)/R);

K_State_Converted = @(T,Dnat,a,m,dH,dS,dCp,Nbp,Salt,SaltRef,Tref,useCp,Beta) spfun(@exp,...
    -dH(a+(m-1)*Beta.StrideH)./(R*T)...
    +(1+Dnat/T).*dS(a+(m-1)*Beta.StrideS)/R...
    -DH_State(a,m,Nbp,Salt,SaltRef)./(R*T)...
    +(1+Dnat/T).*DS_State(a,m,Nbp,Salt,SaltRef)/R...
    +useCp*dCp(a+(m-1)*Beta.StrideCp).*(((1+Dnat/T).*log((T+Dnat)/Tref)-(T+Dnat-Tref)./(T)))/R);

state.DH_State = DH_State;
state.DS_State = DS_State;
state.DH_eq_State = DH_eq_State;
state.DS_eq_State = DS_eq_State;
state.K_State_Converted = K_State_Converted; 

DHseq_conditions = @(p,n,m,conditions) 0*conditions.Nbps_eq(p,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DSseq_conditions = @(p,n,m,conditions) 0.000368*conditions.Nbps_eq(p,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DHseq_conditions_lind = @(p,n,m,conditions) 0*conditions.Nbps_eq(p,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DSseq_conditions_lind = @(p,n,m,conditions) 0.000368*conditions.Nbps_eq(p,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DHseq_conditions_superlind = @(pnlist_paired,m,conditions) 0*conditions.Nbps_eq(JS_M_indx(conditions.Nbps_eq,pnlist_paired(1,:), pnlist_paired(2,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DSseq_conditions_superlind = @(pnlist_paired,m,conditions) 0.000368*conditions.Nbps_eq(JS_M_indx(conditions.Nbps_eq,pnlist_paired(1,:), pnlist_paired(2,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DHdeq_conditions = @(p,q,n,m,conditions) 0*conditions.Nbpd_eq(p,q,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSdeq_conditions = @(p,q,n,m,conditions) 0.000368*conditions.Nbpd_eq(p,q,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DHdeq_conditions_lind = @(p,q,n,m,conditions) 0*conditions.Nbpd_eq(p,q,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSdeq_conditions_lind = @(p,q,n,m,conditions) 0.*conditions.Nbpd_eq(p,q,n).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DHdeq_conditions_superlind = @(pqnlist_paired,m,conditions) 0*conditions.Nbpd_eq(PJS_indx(conditions.Nbpd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:))).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DSdeq_conditions_superlind = @(pqnlist_paired,m,conditions) 0.000368*conditions.Nbpd_eq(PJS_indx(conditions.Nbpd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:))).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DHeq_conditions_mod = @(p,q,r,m,conditions) 0.000368*conditions.Nbp_mod(p,q,r).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSeq_conditions_mod = @(p,q,r,m,conditions) 0.000368*conditions.Nbp_mod(p,q,r).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DHeq_conditions_mod_lind = @(p,qrlist_paired,m,conditions) 0*conditions.Nbp_mod(P_JS_M_indx(Nbp_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DSeq_conditions_mod_lind = @(p,qrlist_paired,m,conditions) 0.000368*conditions.Nbp_mod(P_JS_M_indx(Nbp_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 length(m)]);
DHeq_conditions_mod_superlind = @(pqrlist_paired,m,conditions) 0*conditions.Nbp_mod(PJS_M_indx(Nbp_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DSeq_conditions_mod_superlind = @(pqrlist_paired,m,conditions) 0.000368*conditions.Nbp_mod(PJS_M_indx(Nbp_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 length(m)]);
DHeq_conditions_Complement = @(q,r,m,conditions) 0*conditions.Nbp_Complement(q,r).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSeq_conditions_Complement = @(q,r,m,conditions) 0.000368*conditions.Nbp_Complement(q,r).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DHeq_conditions_Complement_lind = @(qrlist_paired,m,conditions) 0*conditions.Nbp_Complement(JS_M_indx(Nbp_Complement,qrlist_paired(1,:),qrlist_paired(2,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSeq_conditions_Complement_lind = @(qrlist_paired,m,conditions) 0.000368*Nbp_Complement(JS_M_indx(Nbp_Complement,qrlist_paired(1,:),qrlist_paired(2,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DHeq_conditions_Complement_superlind = @(pqrlist_paired,m,conditions) 0*conditions.Nbp_Complement(JS_M_indx(Nbp_Complement,pqrlist_paired(2,:),pqrlist_paired(3,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);
DSeq_conditions_Complement_superlind = @(pqrlist_paired,m,conditions) 0.000368*Nbp_Complement(JS_M_indx(Nbp_Complement,pqrlist_paired(2,:),pqrlist_paired(3,:),1)).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 length(m)]);

% DHeq_conditions_modConfiguration = @(p,q,r,c,m,conditions) 0.*conditions.Nbp_modConfiguration(p,q,r,c).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)), [1 1 1 1 length(m)]);
% DSeq_conditions_modConfiguration = @(p,q,r,c,m,conditions) 0.000368.*conditions.Nbp_modConfiguration(p,q,r,c).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 1 length(m)]);
% 
% DHeq_conditions_ComplementConfiguration = @(p,q,r,c,m,conditions) 0.*conditions.Nbp_ComplementConfiguration(p,q,r,c).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 1 length(m)]);
% DSeq_conditions_ComplementConfiguration = @(p,q,r,c,m,conditions) 0.000368.*conditions.Nbp_ComplementConfiguration(p,q,r,c).*reshape(log(conditions.Salt./conditions.SaltRef_eq(m)),[1 1 1 1 length(m)]);

DHs_eq_superlind = @(T,Tref,pnlist_paired,m,Dnat,conditions) ...
    dHs_eq(JS_M_indx(dHs_eq,pnlist_paired(1,:), pnlist_paired(2,:),m)) + ...
    logical(conditions.UseHeatCapacity)*dCps_eq(JS_M_indx(dCps_eq,pnlist_paired(1,:), pnlist_paired(2,:),m)).*(T+Dnat-Tref) + ...
    DHseq_conditions_superlind(pnlist_paired,m,conditions);
DSs_eq_superlind = @(T,Tref,pnlist_paired,m,Dnat,conditions) ...
    dSs_eq(JS_M_indx(dSs_eq,pnlist_paired(1,:), pnlist_paired(2,:),m)) + ...
    logical(conditions.UseHeatCapacity)*dCps_eq(JS_M_indx(dCps_eq,pnlist_paired(1,:), pnlist_paired(2,:),m)).*log((T+Dnat)/Tref) + ...
    DSseq_conditions_superlind(pnlist_paired,m,conditions);
DGs_eq_superlind = @(T,Tref,pnlist_paired,m,Dnat,conditions) ...
    DHs_eq_superlind(T,Tref,pnlist_paired,m,Dnat,conditions)-(T+Dnat).*DSs_eq_superlind(T,Tref,pnlist_paired,m,Dnat,conditions);
Ks_eq_superlind = @(T,Tref,pnlist_paired,m,Dnat,conditions) spfun(@exp,-DHs_eq_superlind(T,Tref,pnlist_paired,m,Dnat,conditions)/(R*T)+(1+Dnat/T).*DSs_eq_superlind(T,Tref,pnlist_paired,m,Dnat,conditions)/R);
K_S_superlind = @(T,Tref,pnlist_paired,m,c,Dnat,conditions) repmat(multiprod(pn_p_edge_eventsSelfFull,Ks_eq_superlind(T,Tref,pnlist_paired,m,Dnat,conditions)),[1 1 length(c)]);
DHs_eq_lind = @(T,Tref,p,n,m,Dnat,conditions) ...
    dHs_eq(p,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCps_eq(p,n,m).*(T+Dnat-Tref) + ...
    DHseq_conditions_lind(p,n,m,conditions);
DSs_eq_lind = @(T,Tref,p,n,m,Dnat,conditions) ...
    dSs_eq(p,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCps_eq(p,n,m).*log((T+Dnat)/Tref) + ...
    DSseq_conditions_lind(p,n,m,conditions);
DGs_eq_lind = @(T,Tref,p,n,m,Dnat,conditions) DHs_eq_lind(T,Tref,p,n,m,Dnat,conditions)-(T+Dnat).*DSs_eq_lind(T,Tref,p,n,m,Dnat,conditions);
Ks_eq_lind = @(T,Tref,p,n,m,Dnat,conditions) sum(Ns_val(p,n).*spfun(@exp,-DHs_eq_lind(T,Tref,p,n,m,Dnat,conditions)/(R*T)+(1+Dnat/T).*DSs_eq_lind(T,Tref,p,n,m,Dnat,conditions)/R),2);
K_S_lind = @(T,Tref,p,n,m,c,Dnat,conditions) repmat(squeeze(sum(Ks_eq_lind(T,Tref,p,n,m,Dnat,conditions),2)),[1 1 1 length(c)]);

DHs_eq_sc = @(T,Tref,p,n,m,Dnat,conditions) squeeze(dHs_eq(p,n,m) + logical(conditions.UseHeatCapacity)*dCps_eq(p,n,m).*(T+Dnat-Tref) + DHseq_conditions(p,n,m,conditions));
DSs_eq_sc = @(T,Tref,p,n,m,Dnat,conditions) squeeze(dSs_eq(p,n,m) + logical(conditions.UseHeatCapacity)*dCps_eq(p,n,m).*log((T+Dnat)/Tref) + DSseq_conditions(p,n,m,conditions));
DGs_eq_sc = @(T,Tref,p,n,m,Dnat,conditions) DHs_eq_sc(T,Tref,p,n,m,Dnat,conditions) - (T+Dnat).*DSs_eq_sc(T,Tref,p,n,m,Dnat,conditions);
Ks_eq_sc = @(T,Tref,p,n,m,Dnat,conditions) squeeze(repmat(Ns_val(p,n),[1 1 length(m)]).*spfun(@exp,-DHs_eq_sc(T,Tref,p,n,m,Dnat,conditions)/(R*T) + (1+Dnat/T).*DSs_eq_sc(T,Tref,p,n,m,Dnat,conditions)/R));
K_S_sc = @(T,Tref,p,n,m,c,Dnat,conditions) repmat(squeeze(sum(Ks_eq_sc(T,Tref,p,n,m,Dnat,conditions),2)),[1 1 length(c)]);

DHs_eq = @(T,Tref,p,n,m,Dnat,conditions) ...
    repmat(dHs_eq(p,n,m),[1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCps_eq(p,n,m),[1 1 1 length(T)]).*permute(repmat(T+Dnat-Tref,[1 length(p) length(n) length(m)]),[2 3 4 1]) + ...
    repmat(DHseq_conditions(p,n,m,conditions),[1 1 1 length(T)]);
DSs_eq = @(T,Tref,p,n,m,Dnat,conditions) ...
    repmat(dSs_eq(p,n,m),[1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*logical(conditions.UseHeatCapacity)*repmat(dCps_eq(p,n,m),[1 1 1 length(T)]).*permute(repmat(log((T'+Dnat)/Tref),[1 length(p) length(n) length(m)]),[2 3 4 1]) + ...
    repmat(DSseq_conditions(p,n,m,conditions),[1 1 1 length(T)]);
DGs_eq = @(T,Tref,p,n,m,Dnat,conditions) ...
    DHs_eq(T,Tref,p,n,m,Dnat) - permute(repmat((T+Dnat)',[1 length(p) length(n) length(m)]),[2 3 4 1]).*DSs_eq(T,Tref,p,n,m,Salt,Dnat,conditions);
Ks_eq = @(T,Tref,p,n,m,Dnat,conditions) ...
    repmat(Ns_val(p,n),[1 1 length(m) length(T)]).*...
    spfun(@exp,-DHs_eq(T,Tref,p,n,m,Dnat,conditions)./...
    permute(repmat(R*T',[1 length(p) length(n) length(m)]),[2 3 4 1])+...
    permute(repmat(1+Dnat./T',[1 length(p) length(n) length(m)]),[2 3 4 1]).*DSs_eq(T,Tref,p,n,m,Dnat,conditions)/R);
K_S = @(T,Tref,p,n,m,d,c,Dnat,conditions) repmat(squeeze(sum(Ks_eq(T,Tref,p,n,m,Dnat,conditions),2)),[1 1 1 length(d) length(c)]);

Ks_eq_State = @(T,Dnat,m,state,conditions) ...
    state.SelfMultiplicity.*K_State_Converted(T,Dnat,state.S.eventProbeConfiguration_idx.Global(:),m(:).',...
    conditions.dHs_eq,conditions.dSs_eq,conditions.dCps_eq,conditions.Nbps_eq,...
    conditions.Salt,conditions.SaltRef_eq,Tref,conditions.UseHeatCapacity,state.Stride.S);

K_S_State = @(T,Dnat,m,state,conditions) ndSparse(state.S.Glocal*...
    sparse2d(state.S.Multiplicity.Local.*K_State_Converted(T,Dnat,state.S.eventProbeConfiguration_idx.Global(:),m(:).',...
    conditions.dHs_eq,conditions.dSs_eq,conditions.dCps_eq,conditions.Nbps_eq,...
    conditions.Salt,conditions.SaltRef_eq,conditions.Tref,conditions.UseHeatCapacity,state.Stride.S)),[state.nP, length(m)]);

state.Ks_eq_State = Ks_eq_State; clear Ks_eq_State

state.K_S_State = K_S_State; clear K_S_State 

%c_alpha = full(C_alpha_sparse)+1;
%c_alpha = ones(numP)+diag(diag(ones(numP)));

%probe,probe,config,model,temp
DHd_eq_superlind  = @(T,Tref,pqnlist_paired,m,Dnat,conditions) ...
    dHd_eq(PJS_M_indx(dHd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:),m)) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(PJS_M_indx(dCpd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:),m)).*(T+Dnat-Tref) + ...
    DHdeq_conditions_superlind(pqnlist_paired,m,conditions);
DSd_eq_superlind = @(T,Tref,pqnlist_paired,m,Dnat,conditions) ...
    dSd_eq(PJS_M_indx(dSd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:),m)) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(PJS_M_indx(dCpd_eq,pqnlist_paired(1,:),pqnlist_paired(2,:),pqnlist_paired(3,:),m)).*log((T+Dnat)/Tref) + ...
    DSdeq_conditions_superlind(pqnlist_paired,m,conditions);
DGd_eq_superlind = @(T,Tref,pqnlist_paired,m,Dnat,conditions) ...
    DHd_eq_superlind(T,Tref,pqnlist_paired,m,Dnat,conditions)-(T+Dnat).*DSd_eq_superlind(T,Tref,pqnlist_paired,m,Dnat,conditions);
Kd_eq_superlind = @(T,Tref,pqnlist_paired,m,Dnat,conditions) (C_alpha_sparse(PS_indx(C_alpha_sparse,pqnlist_paired(1,:),pqnlist_paired(2,:)))+1).*spfun(@exp,-DHd_eq_superlind(T,Tref,pqnlist_paired,m,Dnat,conditions)./(R*T)+(1+Dnat/T).*DSd_eq_superlind(T,Tref,pqnlist_paired,m,Dnat,conditions)/R);
K_CDeff_superlind = @(pf,T,Tref,p,q,n,m,c,Dnat,conditions) sum(repmat(squeeze(sum(Kd_eq_superlind(T,Tref,pqnlist_paired,m,Dnat,conditions),3)),[1 1 1 length(c)]).*repmat(pagetranspose(sum(permute(repmat(pf,[ones(1,length(size(pf))) 2]),[1 1+length(size(pf)) 2:length(size(pf))]),2)/2),[length(p) 1 1 1]),2);

DHd_eq_lind  = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    dHd_eq(p,q,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(p,q,n,m).*(T+Dnat-Tref) + ...
    DHdeq_conditions_lind(p,q,n,m,conditions);
DSd_eq_lind = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    dSd_eq(p,q,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(p,q,n,m).*log((T+Dnat)/Tref) + ...
    DSdeq_conditions_lind(p,q,n,m,conditions);
DGd_eq_lind = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    DHd_eq_lind(T,Tref,p,q,n,m,Dnat,conditions)-(T+Dnat).*DSd_eq_lind(T,Tref,p,q,n,m,Dnat,conditions);
Kd_eq_lind = @(T,Tref,p,q,n,m,Dnat,conditions) sum(Nc_val(p,q,n).*repmat(C_alpha_sparse(p,q)+1,[1 1 length(n)]).*spfun(@exp,-DHd_eq_lind(T,Tref,p,q,n,m,Dnat,conditions)./(R*T)+(1+Dnat/T).*DSd_eq_lind(T,Tref,p,q,n,m,Dnat,conditions)/R),3);
K_CDeff_lind = @(pf,T,Tref,p,q,n,m,c,Dnat,conditions) sum(repmat(squeeze(sum(Kd_eq_lind(T,Tref,p,q,n,m,Dnat,conditions),3)),[1 1 1 length(c)]).*repmat(pagetranspose(sum(permute(repmat(pf,[ones(1,length(size(pf))) 2]),[1 1+length(size(pf)) 2:length(size(pf))]),2)/2),[length(p) 1 1 1]),2);

DHd_eq_sc = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    squeeze(dHd_eq(p,q,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(p,q,n,m).*(T+Dnat-Tref)+...
    DHdeq_conditions_eq(p,q,n,m,conditions));
DSd_eq_sc = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    squeeze(dSd_eq(p,q,n,m) + ...
    logical(conditions.UseHeatCapacity)*dCpd_eq(p,q,n,m).*log((T+Dnat)/Tref) + ...
    DSdeq_conditions(p,q,n,m,conditions));
DGd_eq_sc = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    DHd_eq_sc(T,Tref,p,q,n,m,Dnat,conditions) - (T+Dnat).*DSd_eq_sc(T,Tref,p,q,n,m,Dnat,conditions);
Kd_eq_sc = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    squeeze(repmat(Nc_val(p,q,n),[1 1 1 length(m)]).*...
    repmat(C_alpha_sparse(p,q)+1,[1 1 length(n) length(m)]).*...
    spfun(@exp,-DHd_eq_sc(T,Tref,p,q,n,m,Dnat,conditions)./(R*T)+...
    (1+Dnat/T).*DSd_eq_sc(T,Tref,p,q,n,m,Dnat,conditions)/R));
K_CDeff_sc = @(pf,T,Tref,p,q,n,m,c,Dnat,conditions) multiprod(repmat(sum(Kd_eq_sc(T,Tref,p,q,n,m,Dnat,conditions),3),[1 1 1 1 length(c)]),sum(permute(repmat(pf,[ones(1,length(size(pf))) 2]),[1 1+length(size(pf)) 2:length(size(pf))]),2)/2);

DHd_eq = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    repmat(dHd_eq(p,q,n,m),[1 1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCpd_eq(p,q,n,m),[1 1 1 1 length(T)]).*permute(repmat(T'+Dnat-Tref,[1 length(p) length(q) length(n) length(m)]),[2 3 4 5 1])+...
    repmat(DHdeq_conditions(p,q,n,m,conditions),[1 1 1 1 length(T)]);
DSd_eq = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    repmat(dSd_eq(p,q,n,m),[1 1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCpd_eq(p,q,n,m),[1 1 1 1 length(T)]).*permute(repmat(log((T'+Dnat)/Tref),[1 length(p) length(q) length(n) length(m)]),[2 3 4 5 1]) + ...
    repmat(DSdeq_conditions(p,q,n,m,conditions),[1 1 1 1 length(T)]);
DGd_eq = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    DHd_eq(T,Tref,p,q,n,m,Dnat)-permute(repmat((T+Dnat)',[1 length(p) length(q) length(n) length(m)]),[2 3 4 5 1]).*DSd_eq(T,Tref,p,q,n,m,Dnat,conditions);
Kd_eq = @(T,Tref,p,q,n,m,Dnat,conditions) ...
    repmat(Nc_val(p,q,n),[1 1 1 length(m) length(T)]).*...
    repmat(C_alpha_sparse(p,q)+1,[1 1 length(n) length(m) length(T)]).*...
    spfun(@exp,-DHd_eq(T,Tref,p,q,n,m,Dnat)./...
    permute(repmat(R*T',[1 length(p) length(q) length(n) length(m)]),[2 3 4 5 1])+...
    permute(repmat(1+Dnat./T',[1 length(p) length(q) length(n) length(m)]),[2 3 4 5 1]).*DSd_eq(T,Tref,p,q,n,m,Dnat,conditions)/R);

%clear c_alpha

K_CDeff = @(pf,T,Tref,p,q,n,m,d,c,Dnat,conditions) multiprod(repmat(squeeze(sum(Kd_eq(T,Tref,p,q,n,m,Dnat,conditions),3)),[1 1 1 1 length(d) length(c)]),sum(permute(repmat(pf,[ones(1,length(size(pf))) 2]),[1 1+length(size(pf)) 2:length(size(pf))]),2)/2);

Kd_eq_State = @(T,Tref,Dnat,m,state,conditions) ...
    state.C.Multiplicity.Local.*K_State_Converted(T,Dnat,state.C.eventProbeProbe_idx.Global(:),m(:).',...
    conditions.dHd_eq,conditions.dSd_eq,conditions.dCpd_eq,conditions.Nbpd_eq,conditions.Salt,conditions.SaltRef_eq,conditions.Tref,conditions.UseHeatCapacity,state.Stride.C);

K_CDeff_State = @(T,Tref,Dnat,m,state,conditions) ndSparse(state.C.Glocal*...
    sparse2d(state.C.Multiplicity.Local.*K_State_Converted(T,Dnat,state.C.eventProbeProbe_idx.Global(:),m(:).',...
    conditions.dHd_eq,conditions.dSd_eq,conditions.dCpd_eq,conditions.Nbpd_eq,conditions.Salt,conditions.SaltRef_eq,conditions.Tref,conditions.UseHeatCapacity,state.Stride.C)),[state.nP, state.nP, length(m)]);

state.Ks_eq_State = Kd_eq_State; clear Kd_eq_State
state.K_S_State = K_CDeff_State; clear K_CDeff_State 

%probe,target,site,model,temp
DHeq_mod_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    dHeq_mod(PJS_M_indx(dHeq_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_mod(PJS_M_indx(dCp_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),m)).*((T+Dnat)-Tref)+...
    DHeq_conditions_mod_superlind(pqrlist_paired,m,conditions);
DSeq_mod_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    dSeq_mod(PJS_M_indx(dSeq_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_mod(PJS_M_indx(dCp_mod,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:),m)).*log((T+Dnat)/Tref)+...
    DSeq_conditions_mod_superlind(pqrlist_paired,m,conditions);
DGeq_mod_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    DHeq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions)-(T+Dnat).*DSeq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions);
Keq_mod_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) DoesProbeBindSite(PJS_indx(DoesProbeBindSite,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:))).*...
    spfun(@exp,-DHeq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions)/(R*T)+ (1+Dnat/T).*DSeq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions)/R);
Keq_mod_superlind_P_TS_M = @(T,Tref,pqrlist_paired,m,Dnat,conditions) permute(multiprod(permute(Keq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions),[2 1]),reshapeFactorRNA),[2 3 1]);

DHeq_mod_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    dHeq_mod(P_JS_M_indx(dHeq_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_mod(P_JS_M_indx(dCp_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m)).*(T+Dnat-Tref)+...
    DHeq_conditions_mod_lind(p,qrlist_paired,m,conditions);
DSeq_mod_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    dSeq_mod(P_JS_M_indx(dSeq_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_mod(P_JS_M_indx(dCp_mod,p,qrlist_paired(1,:),qrlist_paired(2,:),m)).*log((T+Dnat)/Tref)+...
    DSeq_conditions_mod_lind(p,qrlist_paired,m,conditions);
DGeq_mod_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    DHeq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)-(T+Dnat).*DSeq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions);
Keq_mod_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) DoesProbeBindSite(P_JS_indx(DoesProbeBindSite,p,qrlist_paired(1,:),qrlist_paired(2,:))).*...
    spfun(@exp,-DHeq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)/(R*T)+ (1+Dnat/T).*DSeq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)/R);
DHeq_mod_sc = @(T,Tref,p,q,r,m,Dnat,conditions) squeeze(dHeq_mod(p,q,r,m) + logical(conditions.UseHeatCapacity)*dCp_mod(p,q,r,m).*(T+Dnat-Tref) + DHeq_conditions_mod(p,q,r,m,conditions));
DSeq_mod_sc = @(T,Tref,p,q,r,m,Dnat,conditions) squeeze(dSeq_mod(p,q,r,m) + logical(conditions.UseHeatCapacity)*dCp_mod(p,q,r,m).*log((T+Dnat)/Tref) + DSeq_conditions_mod(p,q,r,m,conditions));
DGeq_mod_sc = @(T,Tref,p,q,r,m,Dnat,conditions) DHeq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions) - (T+Dnat).*DSeq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions);
Keq_mod_sc = @(T,Tref,p,q,r,m,Dnat,conditions) squeeze(DoesProbeBindSite(p,q,r).*...
    spfun(@exp,-DHeq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions)./(R*T) + (1+Dnat/T).*DSeq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions)/R));
DHeq_mod = @(T,Tref,p,q,r,m,Dnat,conditions) ...
    repmat(dHeq_mod(p,q,r,m),[1 1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCp_mod(p,q,r,m),[1 1 1 1 length(T)]).*permute(repmat(T'+Dnat-Tref,[1 length(p) length(q) length(r) length(m)]),[2 3 4 5 1])+...
    repmat(DHeq_conditions_mod(p,q,r,m,conditions),[1 1 1 1 length(T)]);
DSeq_mod = @(T,Tref,p,q,r,m,Dnat,conditions) ...
    repmat(dSeq_mod(p,q,r,m),[1 1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCp_mod(p,q,r,m),[1 1 1 1 length(T)]).*permute(repmat(log((T'+Dnat)/Tref),[1 length(p) length(q) length(r) length(m)]),[2 3 4 5 1])+...
    repmat(DSeq_conditions_mod(p,q,r,m,conditions),[1 1 1 1 length(T)]);
DGeq_mod = @(T,Tref,p,q,r,m,Dnat,conditions) ...
    DHeq_mod(T,Tref,p,q,r,m,Dnat,conditions) - permute(repmat((T+Dnat)',[1 length(p) length(q) length(r) length(m)]),[2 3 4 5 1]).*DSeq_mod(T,Tref,p,q,r,m,Dnat,conditions);
Keq_mod = @(T,Tref,p,q,r,m,Dnat,conditions) repmat(DoesProbeBindSite(p,q,r),[1 1 1 length(m) length(T)]).*...
    spfun(@exp,-DHeq_mod(T,Tref,p,q,r,m,Dnat,conditions)./...
    permute(repmat(R*T',[1 length(p) length(q) length(r) length(m)]),[2 3 4 5 1])+...
    permute(repmat(1+Dnat./T',[1 length(p) length(q) length(r) length(m)]),[2 3 4 5 1]).*DSeq_mod(T,Tref,p,q,r,m,Dnat,conditions)/R);

% Kmod_eq_State = @(T,Tref,Dnat,m,state,conditions) ...
%     state.C.Multiplicity.Local.*K_State_Converted(T,Dnat,state.C.eventProbeProbe_idx.Global(:),m(:).',...
%     conditions.dH_mod,conditions.dSd_eq,conditions.dCpd_eq,conditions.Nbpd_eq,conditions.Salt,conditions.SaltRef_eq,conditions.Tref,conditions.UseHeatCapacity,state.Stride.C);
% 
% K_CDeff_State = @(T,Tref,Dnat,m,state,conditions) ndSparse(state.C.Glocal*...
%     sparse2d(state.C.Multiplicity.Local.*K_State_Converted(T,Dnat,state.C.eventProbeProbe_idx.Global(:),m(:).',...
%     conditions.dHd_eq,conditions.dSd_eq,conditions.dCpd_eq,conditions.Nbpd_eq,conditions.Salt,conditions.SaltRef_eq,conditions.Tref,conditions.UseHeatCapacity,state.Stride.C)),[state.nP, state.nP, length(m)]);
% 
% state.C = struct();
% state.C.Existence = Nc_val;
% state.C.maxConfiguration = Nc_Config;
% state.C.numEvents = nR_Cross;
% state.C.ListGlobal = pqnList_Cross;
% state.C.ListLocal = pqnList_CrossLocal;
% state.C.eventProbeConfiguration_idx.Global = sub2ind(size(Nc_val),pqnList_Cross(1,:),pqnList_Cross(2,:),pqnList_Cross(3,:));
% 
% state.C.eventProbeProbe_idx.Global = sub2ind([numP,numP],pqnList_Cross(1,:),pqnList_Cross(2,:));
% state.C.eventProbeProbe_idx.Local = sub2ind([nP,nP],pqnList_CrossLocal(1,:),pqnList_CrossLocal(2,:));
% state.C.Gglobal = sparse(state.C.eventProbeProbe_idx.Global(:), 1:nR_Cross, 1, numP^2, nR_Cross);
% state.C.Glocal = sparse(state.C.eventProbeProbe_idx.Local(:), 1:nR_Cross, 1, nP^2, nR_Cross);
% state.C.Multiplicity.Local = (1+C_alpha_sparse(state.C.eventProbeProbe_idx.Global(:))).*Nc_val(state.C.eventProbeConfiguration_idx.Global(:));
% 
% state.Kmod_eq_State = Kmod_eq_State; clear Kmod_eq_State
% state.K_mod_State = K_mod_State; clear K_mod_State 
% ProbeTarget.numEvents = numel(p_idx);
% ProbeTarget.numTargets = size(DoesProbeBindSite,2);
% ProbeTarget.pts_List = [Pset(p_idx(:)); t_idx(:).'; s_idx(:).'];
% ProbeTarget.EventProbe_Global = Pset(p_idx(:));
% ProbeTarget.EventProbe_Local = p_idx(:);
% ProbeTarget.EventTarget = t_idx(:);
% ProbeTarget.EventSite = s_idx(:);
% ProbeTarget.TargetToEvent = sparse((1:ProbeTarget.numEvents).',ProbeTarget.EventTarget,1,ProbeTarget.numEvents,ProbeTarget.numTargets);
% ProbeTarget.activeTargets = @(Expression,SelectedCells) any(Expression(:,SelectedCells)>0,2);
% ProbeTarget.activeEvent = @(activeTargets) activeTargets(ProbeTarget.EventTarget);
% ProbeTarget.activeEventIdxAnon = @(activeTargets) activeTargets(ProbeTarget.EventTarget);
% ProbeTarget.activeEventIdxFcn = @(Expression,SelectedCells) find(any(Expression(ProbeTarget.EventTarget,SelectedCells)>0,2));
% ProbeTarget.active_pts_ListFcn = @(Expression,SelectedCells) ProbeTarget.pts_List(:,ProbeTarget.activeEventIdxFcn(Expression,SelectedCells));
% [ProbeIDs,~,eventProbe] = unique(ProbeTarget.pts_List(1,:).','stable');
% [TargetSiteIDs,~,eventTS] = unique(ProbeTarget.pts_List(2:3,:).','rows','stable');
% nEvents = size(ProbeTarget.pts_List,2);
% nProbes = numel(ProbeIDs);
% nTS = size(TargetSiteIDs,1);
% eventPair = sub2ind([nProbes,nTS],eventProbe,eventTS);
% Gprobe = sparse(eventProbe,1:nEvents,1,nProbes,nEvents);
% Gts = sparse(eventTS,1:nEvents,1,nTS,nEvents);
% Gpair = sparse(eventPair, 1:nEvents,1, nProbes*nTS, nEvents);
% reshapeFactorG = permute(ndSparse(Gprobe,[nProbes 1 nEvents]).*ndSparse(Gts,[1 nTS nEvents]),[3 1 2]);
% ProbeTarget.Gprobe = Gprobe; clear Gprobe
% ProbeTarget.Gts = Gts; clear Gts
% ProbeTarget.Gpair = Gpair; clear Gpair
% ProbeTarget.reshapeFactorG = reshapeFactorG; clear reshapeFactorG
% state.PTS = ProbeTarget; clear ProbeTarget

% DHeq_modConfiguration =  @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat(dHeq_modConfiguration(p,q,r,c,m), [1 1 1 1 1 length(T)]) + ...
%  logical(conditions.UseHeatCapacity).*repmat(dCp_modConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]).*permute(repmat(T(:)+Dnat-Tref, [1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]) + ...
%  repmat(DHeq_conditions_modConfiguration(p,q,r,c,m,conditions),[1 1 1 1 1 length(T)]);
% DSeq_modConfiguration = @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat(dSeq_modConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]) + ...
%  logical(conditions.UseHeatCapacity).*repmat(dCp_modConfiguration(p,q,r,c,m), [1 1 1 1 1 length(T)]).*permute(repmat(log((T(:)+Dnat)./Tref),[1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]) ...
%  + repmat(DSeq_conditions_modConfiguration(p,q,r,c,m,conditions), [1 1 1 1 1 length(T)]);
% 
% DGeq_modConfiguration = @(T,Tref,p,q,r,c,m,Dnat,conditions) DHeq_modConfiguration(T,Tref,p,q,r,c,m,Dnat,conditions) - permute(repmat(T(:)+Dnat, [1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]).*DSeq_modConfiguration(T,Tref,p,q,r,c,m,Dnat,conditions);
% Keq_modConfiguration = @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat(DoesProbeBindSiteInConfiguration2(p,q,r,c),[1 1 1 1 length(m) length(T)]).*...
%  spfun(@exp, -DHeq_modConfiguration(T,Tref,p,q,r,c,m,Dnat,conditions) ./ ...
%     permute(repmat(R*T(:),[1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1])+ ...
%    permute(repmat(1+Dnat./T(:),[1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]).*DSeq_modConfiguration(T,Tref,p,q,r,c,m,Dnat,conditions)./R);

%target,site,model,temp
DHeq_Complement_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    dHeq_Complement(JS_M_indx(dHeq_Complement,pqrlist_paired(2,ts_by_unDNA),pqrlist_paired(3,ts_by_unDNA),m)) +...
    logical(conditions.UseHeatCapacity)*dCp_Complement(JS_M_indx(dCp_Complement,pqrlist_paired(2,ts_by_unDNA),pqrlist_paired(3,ts_by_unDNA),m)).*(T+Dnat-Tref)+...
    DHeq_conditions_Complement_superlind(pqrlist_paired(2:3,ts_by_unDNA),m,conditions);
DSeq_Complement_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    dSeq_Complement(JS_M_indx(dSeq_Complement,pqrlist_paired(2,:),pqrlist_paired(3,:),m)) +...
    logical(conditions.UseHeatCapacity)*dCp_Complement(JS_M_indx(dCp_Complement,pqrlist_paired(2,:),pqrlist_paired(3,:),m)).*log((T+Dnat)/Tref)+...
    DSeq_conditions_Complement_superlind(pqrlist_paired(2:3,:),m,conditions);
DGeq_Complement_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) ...
    DHeq_Complement_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions)-(T+Dnat).*DSeq_Complement_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions);
Keq_Complement_superlind = @(T,Tref,pqrlist_paired,m,Dnat,conditions) DoesTargetHaveSite(PJS_indx(DoesTargetHaveSite,pqrlist_paired(1,:),pqrlist_paired(2,:),pqrlist_paired(3,:))).*...
    spfun(@exp,-DHeq_Complement_superlind(T,Tref,pqrlist_paired(1,:),pqrlist_paired(2:3,:),m,Dnat,conditions)/(R*T) + (1+Dnat/T).*DSeq_Complement_superlind(T,Tref,pqrlist_paired(1,:),pqrlist_paired(2:3,:),m,Dnat,conditions)/R);
Keq_Complement_superlind_P_TS_M = @(T,Tref,pqrlist_paired,m,Dnat,conditions) permute(multiprod(permute(Keq_Complement_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions),[2 1]),reshapeFactorDNA),[2 3 1]);

DHeq_Complement_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    dHeq_Complement(JS_M_indx(dHeq_Complement,qrlist_paired(1,:),qrlist_paired(2,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_Complement(JS_M_indx(dCp_Complement,qrlist_paired(1,:),qrlist_paired(2,:),m)).*(T+Dnat-Tref)+...
    DHeq_conditions_Complement_lind(qrlist_paired,m,conditions);
DSeq_Complement_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    dSeq_Complement(JS_M_indx(dSeq_Complement,qrlist_paired(1,:),qrlist_paired(2,:),m))+...
    logical(conditions.UseHeatCapacity)*dCp_Complement(JS_M_indx(dCp_Complement,qrlist_paired(1,:),qrlist_paired(2,:),m)).*log((T+Dnat)/Tref)+...
    DSeq_conditions_Complement_lind(qrlist_paired,m,conditions);
DGeq_Complement_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) ...
    DHeq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)-(T+Dnat).*DSeq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions);
Keq_Complement_lind = @(T,Tref,p,qrlist_paired,m,Dnat,conditions) DoesTargetHaveSite(P_JS_indx(DoesTargetHaveSite,p,qrlist_paired(1,:),qrlist_paired(2,:))).*...
    spfun(@exp,-DHeq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)/(R*T)+ (1+Dnat/T).*DSeq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions)/R);

DHeq_Complement_sc = @(T,Tref,q,r,m,Dnat,conditions) ...
    dHeq_Complement(q,r,m) + ...
    logical(conditions.UseHeatCapacity)*dCp_Complement(q,r,m).*(T+Dnat-Tref)+...
    DHeq_conditions_Complement(q,r,m,conditions);
DSeq_Complement_sc = @(T,Tref,q,r,m,Dnat,conditions) ...
    squeeze(dSeq_Complement(q,r,m) + ...
    logical(conditions.UseHeatCapacity)*dCp_Complement(q,r,m).*log((T+Dnat)/Tref)+...
    DSeq_conditions_Complement(q,r,m,conditions));
DGeq_Complement_sc = @(T,Tref,q,r,m,Dnat,conditions) ...
    DHeq_Complement_sc(T,Tref,q,r,m,Dnat)- (T+Dnat).*DSeq_Complement_sc(T,Tref,q,r,m,Dnat,conditions);
Keq_Complement_sc = @(T,Tref,q,r,m,Dnat,conditions) ...
    squeeze(repmat(DoesTargetHaveSite(q,r),[1 1 length(m)]).*...
    spfun(@exp,-DHeq_Complement_sc(T,Tref,q,r,m,Dnat,conditions)./(R*T) + ...
    (1+Dnat./T).*DSeq_Complement_sc(T,Tref,q,r,m,Dnat,conditions)/R));
DHeq_Complement = @(T,Tref,q,r,m,Dnat,conditions) ...
    repmat(dHeq_Complement(q,r,m),[1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCp_Complement(q,r,m),[1 1 1 length(T)]).*permute(repmat(T'+Dnat-Tref,[1 length(q) length(r) length(m)]),[2 3 4 1])+...
    repmat(DHeq_conditions_Complement(q,r,m,conditions),[1 1 1 length(T)]);
DSeq_Complement = @(T,Tref,q,r,m,Dnat,conditions) ...
    repmat(dSeq_Complement(q,r,m),[1 1 1 length(T)]) + ...
    logical(conditions.UseHeatCapacity)*repmat(dCp_Complement(q,r,m),[1 1 1 length(T)]).*permute(repmat(log((T'+Dnat)/Tref),[1 length(q) length(r) length(m)]),[2 3 4 1])+...
    repmat(DSeq_conditions_Complement(q,r,m,conditions),[1 1 1 length(T)]);
DGeq_Complement = @(T,Tref,q,r,m,Dnat,conditions) DHeq_Complement(T,Tref,q,r,m,Dnat,conditions)-...
    permute(repmat(T'+Dnat,[1 length(q) length(r) length(m)]),[2 3 4 1]).*DSeq_Complement(T,Tref,q,r,m,Dnat,conditions);
Keq_Complement = @(T,Tref,q,r,m,Dnat,conditions) ...
    repmat(DoesTargetHaveSite(q,r),[1 1 length(m) length(T)]).*...
    spfun(@exp,-DHeq_Complement(T,Tref,q,r,m,Dnat,conditions)./...
    permute(repmat(R*T',[1 length(q) length(r) length(m)]),[2 3 4 1])+...
    permute(repmat(1+Dnat./T',[1 length(q) length(r) length(m)]),[2 3 4 1]).*DSeq_Complement(T,Tref,q,r,m,Dnat,conditions)/R);


% DHeq_ComplementConfiguration = @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat(dHeq_ComplementConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]) ...
%  + logical(conditions.UseHeatCapacity) .* ...
%  repmat(dCp_ComplementConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]) .* ...
%  permute(repmat(T(:)+Dnat-Tref,[1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]) ...
%  + repmat(DHeq_conditions_ComplementConfiguration(p,q,r,c,m,conditions),[1 1 1 1 1 length(T)]);
% 
% DSeq_ComplementConfiguration = @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat(dSeq_ComplementConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]) ...
%  + logical(conditions.UseHeatCapacity) .* ...
%  repmat(dCp_ComplementConfiguration(p,q,r,c,m),[1 1 1 1 1 length(T)]) .* ...
%  permute(repmat(log((T(:)+Dnat)./Tref),[1 length(p) length(q) length(r) length(c) length(m)]),[2 3 4 5 6 1]) ...
%  + repmat(DSeq_conditions_ComplementConfiguration(p,q,r,c,m,conditions),[1 1 1 1 1 length(T)]);
% DGeq_ComplementConfiguration = ...
%  @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  DHeq_ComplementConfiguration( ...
%    T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  - permute( ...
%      repmat(T(:)+Dnat, ...
%        [1 length(p) length(q) length(r) length(c) length(m)]), ...
%      [2 3 4 5 6 1]) .* ...
%    DSeq_ComplementConfiguration( ...
%      T,Tref,p,q,r,c,m,Dnat,conditions);
% 
% Keq_ComplementConfiguration = ...
%  @(T,Tref,p,q,r,c,m,Dnat,conditions) ...
%  repmat( ...
%    DoesProbeBindSiteInConfiguration2(p,q,r,c), ...
%    [1 1 1 1 length(m) length(T)]) .* ...
%  spfun(@exp, ...
%    -DHeq_ComplementConfiguration( ...
%       T,Tref,p,q,r,c,m,Dnat,conditions) ./ ...
%     permute( ...
%       repmat(R*T(:), ...
%         [1 length(p) length(q) length(r) length(c) length(m)]), ...
%       [2 3 4 5 6 1]) ...
%    +permute( ...
%       repmat(1+Dnat./T(:), ...
%         [1 length(p) length(q) length(r) length(c) length(m)]), ...
%       [2 3 4 5 6 1]) .* ...
%     DSeq_ComplementConfiguration( ...
%       T,Tref,p,q,r,c,m,Dnat,conditions)./R);



sub_base_superlind = @(pf,T,Tref,pqrlist_paired,m,c,Dnat,conditions) multiprod(ndSparse(ts_pts_edge_eventsRNA),repmat(Keq_mod_superlind(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 length(c)]).*pf(pts_edge_eventsRNA_p,:,:));
sub_base_lind = @(pf,T,Tref,p,qrlist_paired,m,c,Dnat,conditions) sum(repmat(Keq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]).*permute(repmat(pf,[1 1 1 length(qrlist_paired(1,:))]),[1 4 2 3]),1);
sub_base_sc = @(pf,T,Tref,p,q,r,m,c,Dnat,conditions) sum(repmat(Keq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 length(c)]).*permute(repmat(pf,[1 1 1 length(q) length(r)]),[1 4 5 2 3]),1);
sub_base = @(pf,T,Tref,p,q,r,m,d,c,Dnat,conditions) sum(repmat(Keq_mod(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 1 length(d) length(c)]).*...
    permute(repmat(pf,[1 1 1 1 1 length(q) length(r)]),[1 6 7 2 3 4 5]),1);% [1 x N_Targets x N_sites x N_Models x N_Temperatures x N_Dilutions x N_CellLines]
sub_RNA_superlind = @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(permute(repmat(cExpressionMatrix(pqrlist_paired(2,ts_by_unRNA),c),[1 1 length(m)]),[1 3 2])./ndSparse(1+sub_base_superlind(pf,T,Tref,pqrlist_paired,m,c,Dnat,conditions)),[1 1 1 length(unique(pqrlist_paired(1,:)))]),[4 1 2 3]);
sub_RNA_lind = @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(qrlist_paired(1,:),c),[1 1 length(p) length(m)]),[3 1 4 2])./ndSparse(1+sub_base_lind(pf,T,Tref,p,qrlist_paired,m,c,Dnat,conditions));
sub_RNA_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m)]),[3 1 4 5 2])./ndSparse(1+sub_base_sc(pf,T,Tref,p,q,r,m,c,Dnat,conditions));
sub_RNA = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m) length(T) length(d)]),...
    [3 1 4 5 6 7 2])./permute(repmat(permute(ndSparse(1+sub_base(pf,T,Tref,p,q,r,m,d,c,Dnat,conditions)),[2 3 4 5 6 7 1]),[1 1 1 1 1 1 length(p)]),[7 1 2 3 4 5 6]);

sub_DNA_superlind = @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) 2*spfun(spfunction, 4*permute(repmat(cExpressionMatrix(qrlist_paired(2,ts_by_unDNA),c),[1 1 size(reshapeFactorRNA,2) length(m)]),[3 1 4 2]).*...
    repmat(Keq_Complement_superlind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 1 length(c)])./ndSparse(1+sub_base_superlind(pf,T,Tref,pqrlist_paired,m,c,Dnat,conditions)))./...
    repmat(Keq_Complement_superlind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]);
sub_DNA_lind = @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) 2*spfun(spfunction, 4*permute(repmat(cExpressionMatrix(qrlist_paired(1,:),c),[1 1 length(p) length(m)]),[3 1 4 2]).*...
    repmat(Keq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 1 length(c)])./ndSparse(1+sub_base_lind(pf,T,Tref,p,qrlist_paired,m,c,Dnat,conditions)))./...
    repmat(Keq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]);
sub_DNA_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions) 2*spfun(spfunction,4*permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m)]),[3 1 4 5 2]).*...
    permute(repmat(Keq_Complement_sc(T,Tref,q,r,m,Dnat,conditions),[1 1 1 length(p) length(c)]),[4 1 2 3 5])./ndSparse(1+sub_base_sc(pf,T,Tref,p,q,r,m,c,Dnat,conditions)))./permute(repmat(Keq_Complement_sc(T,Tref,q,r,m,Dnat,conditions),[1 1 1 length(p) length(c)]),[4 1 2 3 5]);
sub_DNA = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions) 2*spfun(spfunction,...
    4*permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m) length(T) length(d)]),[3 1 4 5 6 7 2]).*...
    permute(repmat(Keq_Complement(T,Tref,q,r,m,Dnat,conditions),[1 1 1 1 length(p) length(d) length(c)]),[5 1 2 3 4 6 7])./...
    ndSparse(1+sub_base(pf,T,Tref,p,q,r,m,d,c,Dnat,conditions)))./permute(repmat(Keq_Complement(T,Tref,q,r,m,Dnat,conditions),[1 1 1 1 length(p) length(d) length(c)]),[5 1 2 3 4 6 7]);

sub_DNA_Complement_superlind= @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(pqrlist_paired(2,ts_by_unDNA),c),[1 1 size(reshapeFactorRNA,2) length(m)]),[3 1 4 2])./...
    ndSparse(1+sub_DNA_superlind(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)).*...
    repmat(Keq_Complement_lind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]);
sub_DNA_Complement_lind= @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(qrlist_paired(1,:),c),[1 1 length(p) length(m)]),[3 1 4 2])./...
    ndSparse(1+sub_DNA_lind(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)).*...
    permute(repmat(Keq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 length(p) length(c)]),[3 1 2 4]);
sub_DNA_Complement_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m)]),[3 1 4 5 2])./...
    ndSparse(1+sub_DNA_sc(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions)).*permute(repmat(Keq_Complement_sc(T,Tref,q,r,m,Dnat,conditions),[1 1 1 length(p) length(c)]),[4 1 2 3 5]);
sub_DNA_Complement = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions) permute(repmat(cExpressionMatrix(q,c),[1 1 length(p) length(r) length(m) length(T) length(d)]),...
    [3 1 4 5 6 7 2])./ndSparse(1+sub_DNA(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions).*permute(repmat(Keq_Complement(T,Tref,q,r,m,Dnat,conditions),[1 1 1 1 length(p) length(d) length(c)]),[5 1 2 3 4 6 7]));



h_RNA_superlind = @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_mod_superlind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]).*...
    sub_RNA_superlind(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_RNA_lind = @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]).*...
    sub_RNA_lind(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_RNA_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 length(c)]).*...
    sub_RNA_sc(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');
h_RNA = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_mod(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 1 length(d) length(c)]).*...
    sub_RNA(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');

h_DNA_superlind = @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_mod_superlind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]).*...
    sub_DNA_superlind(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_DNA_lind = @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_mod_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 1 length(c)]).*...
    sub_DNA_lind(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_DNA_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_mod_sc(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 length(c)]).*...
    sub_DNA_sc(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');
h_DNA = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_mod(T,Tref,p,q,r,m,Dnat,conditions),[1 1 1 1 1 length(d) length(c)]).*...
    sub_DNA(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');

h_DNA_Complement_superlind = @(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_Complement_superlind_P_TS_M(T,Tref,pqrlist_paired,m,Dnat,conditions),[1 1 length(p) length(c)]).*...
    sub_DNA_superlind(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions).*sub_DNA_Complement_superlind(pf,T,Tref,pqrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_DNA_Complement_lind = @(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions)  sum(repmat(Keq_Complement_lind(T,Tref,p,qrlist_paired,m,Dnat,conditions),[1 1 length(p) length(c)]).*...
    sub_DNA_lind(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions).*sub_DNA_Complement_lind(pf,T,Tref,p,qrlist_paired,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan');
h_DNA_Complement_sc = @(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_Complement_sc(T,Tref,q,r,m,Dnat,conditions),[1 1 1 length(p) length(c)]).*...
    sub_DNA_sc(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions).*sub_DNA_Complement_sc(pf,T,Tref,p,q,r,m,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');
h_DNA_Complement = @(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions)  sum(sum(repmat(Keq_Complement(T,Tref,q,r,m,Dnat,conditions),[1 1 1 1 length(probes) length(d) length(c)]).*...
    sub_DNA(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions).*sub_DNA_Complement(pf,T,Tref,p,q,r,m,d,c,cExpressionMatrix,Dnat,conditions),2,'omitnan'),3,'omitnan');


superlinearIndexed = struct();
superlinearIndexed.solverType=3;
superlinearIndexed.Paired_RNAProbeTargetSites = ptsList_RNA;
superlinearIndexed.Paired_DNAProbeTargetSites = ptsList_DNA;
superlinearIndexed.Paired_ProbeSelfConfig = pnList_Self;
superlinearIndexed.Paired_ProbeCrossConfig = pqnList_Cross;
% superlinearIndexed.pn_p_edge_eventsSelf = pn_p_edge_eventsSelfFull;
% superlinearIndexed.pn_n_edge_eventsSelf =  pn_n_edge_eventsSelf;
% superlinearIndexed.pqn_p_edge_eventsCross = pqn_p_edge_eventsCross;
% superlinearIndexed.pqn_q_edge_eventsCross = pqn_q_edge_eventsCross;
% superlinearIndexed.pqn_n_edge_eventsCross = pqn_n_edge_eventsCross;
% superlinearIndexed.pqn_pq_edge_eventsCross = pqn_pq_edge_eventsCross;
superlinearIndexed.dGeq_Self = DGs_eq_superlind;
superlinearIndexed.dGeq_Cross = DGd_eq_superlind;
superlinearIndexed.dGeq_mod = DGeq_mod_superlind;
superlinearIndexed.dGeq_Complement = DGeq_Complement_superlind;
superlinearIndexed.Ks_eq = Ks_eq_superlind;
superlinearIndexed.Kd_eq = Kd_eq_superlind;
superlinearIndexed.Keq_mod = Keq_mod_superlind;
superlinearIndexed.Keq_mod_P_TS_M = Keq_mod_superlind_P_TS_M;
superlinearIndexed.Keq_Complement = Keq_Complement_superlind;
superlinearIndexed.Keq_Complement_P_TS_M = Keq_Complement_superlind_P_TS_M;
superlinearIndexed.K_S = K_S_superlind;
superlinearIndexed.K_CDeff = K_CDeff_superlind;
superlinearIndexed.sub_base = sub_base_superlind;
superlinearIndexed.sub_RNA = sub_RNA_superlind;
superlinearIndexed.sub_DNA = sub_DNA_superlind;
superlinearIndexed.sub_DNA_Complement = sub_DNA_Complement_superlind;
superlinearIndexed.h_RNA = h_RNA_superlind;
superlinearIndexed.h_DNA = h_DNA_superlind;
superlinearIndexed.h_DNA_Complement = h_DNA_Complement_superlind;
superlinearIndexed.UniqueTargetSites_For_IndexedEventsRNA = ts_by_unRNA;
%superlinearIndexed.ProbesIndex_For_IndexedEventsRNA = pts_edge_eventsRNA_p;
superlinearIndexed.Probes_by_IndexedEventsRNA = p_pts_edge_eventsRNA;
superlinearIndexed.TargetSites_by_IndexedEventsRNA = ts_pts_edge_eventsRNA;
% superlinearIndexed.TargetSitesIndex_For_IndexedEventsRNA = pts_edge_eventsRNA_ts;
superlinearIndexed.P_TS_reshapeFactorRNA = reshapeFactorRNA;
superlinearIndexed.pRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unRNA)]),[1 4 2 3])./...
    (sum(repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unRNA)]),[1 4 2 3]),1)+...
    sub_RNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
superlinearIndexed.pDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unDNA)]),[1 4 2 3])./...
    (sum(repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unDNA)]),[1 4 2 3]),1)+...
    permute(repmat(Keq_Complement_superlind_P_TS_M(Tvec,Tref,Pset,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 size(reshapeFactorRNA,2)]),[4 1 2 3]).*...
    sub_DNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions)+...
    sub_DNA_Complement_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
superlinearIndexed.cRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unRNA)]),[1 4 2 3]);
superlinearIndexed.cDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_superlind_P_TS_M(Tvec,Tref,Paired_ProbeTargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_superlind(CProbes_Free,Tvec,Tref,Paired_ProbeTargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(ts_by_unDNA)]),[1 4 2 3]);

linearIndexed = struct();
linearIndexed.solverType=0;
linearIndexed.Paired_RNATargetSites = tsList_RNA;
linearIndexed.Paired_DNATargetSites = tsList_DNA;
linearIndexed.Paired_ProbeSelfConfig = pnList_Self;
linearIndexed.Paired_ProbeCrossConfig = pqnList_Cross;
linearIndexed.dGeq_Self = DGs_eq_lind;
linearIndexed.dGeq_Cross = DGd_eq_lind;
linearIndexed.dGeq_mod = DGeq_mod_lind;
linearIndexed.dGeq_Complement = DGeq_Complement_lind;
linearIndexed.Ks_eq = Ks_eq_lind;
linearIndexed.Kd_eq = Kd_eq_lind;
linearIndexed.Keq_mod = Keq_mod_lind;
linearIndexed.Keq_Complement = Keq_Complement_lind;
linearIndexed.K_S = K_S_lind;
linearIndexed.K_CDeff = K_CDeff_lind;
linearIndexed.sub_base = sub_base_lind;
linearIndexed.sub_RNA = sub_RNA_lind;
linearIndexed.sub_DNA = sub_DNA_lind;
linearIndexed.sub_DNA_Complement = sub_DNA_Complement_lind;
linearIndexed.h_RNA = h_RNA_lind;
linearIndexed.h_DNA = h_DNA_lind;
linearIndexed.h_DNA_Complement = h_DNA_Complement_lind;
linearIndexed.pRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3])./...
    (sum(repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3]),1)+...
    sub_RNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
linearIndexed.pDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3])./...
    (sum(repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3]),1)+...
    permute(repmat(Keq_Complement_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Pset)]),[4 1 2 3]).*...
    sub_DNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions)+...
    sub_DNA_Complement_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
linearIndexed.cRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_RNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3]);
linearIndexed.cDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_lind(Tvec,Tref,Pset,Paired_TargetSites,Mvec,Dnat,conditions),[1 1 1 length(Cvec)]).*...
    sub_DNA_lind(CProbes_Free,Tvec,Tref,Pset,Paired_TargetSites,Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Paired_TargetSites(1,:))]),[1 4 2 3]);

MultiDim_PJSMC = struct();
MultiDim_PJSMC.solverType=1;
MultiDim_PJSMC.dGeq_Self = DGs_eq_sc;
MultiDim_PJSMC.dGeq_Cross = DGd_eq_sc;
MultiDim_PJSMC.dGeq_mod = DGeq_mod_sc;
MultiDim_PJSMC.dGeq_Complement = DGeq_Complement_sc;
MultiDim_PJSMC.K_S = K_S_sc;
MultiDim_PJSMC.K_CDeff  = K_CDeff_sc;
MultiDim_PJSMC.sub_base = sub_base_sc;
MultiDim_PJSMC.sub_RNA = sub_RNA_sc;
MultiDim_PJSMC.sub_DNA = sub_DNA_sc;
MultiDim_PJSMC.sub_DNA_Complement = sub_DNA_Complement_sc;
MultiDim_PJSMC.h_RNA = h_RNA_sc;
MultiDim_PJSMC.h_DNA = h_DNA_sc;
MultiDim_PJSMC.h_DNA_Complement = h_DNA_Complement_sc;
MultiDim_PJSMC.pRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    (repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_RNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3]))./...
    (sum(repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_RNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3]),1)+...
    sub_RNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
MultiDim_PJSMC.pDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,cExpressionMatrix,Dnat,conditions)...
    repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_DNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3])./...
    (sum(repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_DNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3]),1)+...
    permute(repmat(Keq_Complement_sc(Tvec,Tref,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 length(Pset) length(Cvec)]),[4 1 2 3 5]).*...
    sub_DNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    sub_DNA_Complement_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions)+...
    sub_DNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions));
MultiDim_PJSMC.cRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_RNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3]);
MultiDim_PJSMC.cDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod_sc(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_DNA_sc(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 4 5 2 3]);

MultiDim_PJSMTDC = struct();
MultiDim_PJSMTDC.solverType=2;
MultiDim_PJSMTDC.dGeq_Self = DGs_eq;
MultiDim_PJSMTDC.dGeq_Cross = DGd_eq;
MultiDim_PJSMTDC.dGeq_mod = DGeq_mod;
MultiDim_PJSMTDC.dGeq_Complement = DGeq_Complement;
MultiDim_PJSMTDC.Ks_eq = Ks_eq;
MultiDim_PJSMTDC.Kd_eq = Kd_eq;
MultiDim_PJSMTDC.Keq_mod = Keq_mod;
MultiDim_PJSMTDC.Keq_Complement = Keq_Complement;
MultiDim_PJSMTDC.K_S = K_S;
MultiDim_PJSMTDC.K_CDeff = K_CDeff;
MultiDim_PJSMTDC.sub_base = sub_base;
MultiDim_PJSMTDC.sub_RNA = sub_RNA;
MultiDim_PJSMTDC.sub_DNA = sub_DNA;
MultiDim_PJSMTDC.sub_DNA_Complement = sub_DNA_Complement;
MultiDim_PJSMTDC.h_RNA = h_RNA;
MultiDim_PJSMTDC.h_DNA = h_DNA;
MultiDim_PJSMTDC.h_DNA_Complement = h_DNA_Complement;
MultiDim_PJSMTDC.pRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    (repmat(Keq_mod(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_RNA(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5]))./...
    (sum(repmat(Keq_mod(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Cvec)]).*...
    sub_RNA(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5]),1)+...
    sub_RNA(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions));
MultiDim_PJSMTDC.pDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions)...
    repmat(Keq_mod(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 1 length(Dvec) length(Cvec)]).*...
    sub_DNA(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5])./...
    (sum(repmat(Keq_mod(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 1 length(Dvec) length(Cvec)]).*...
    sub_DNA(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5]),1)+...
    permute(repmat(Keq_Complement(Tvec,Tref,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 length(Pset) length(Dvec) length(Cvec)]),[5 1 2 3 4 6 7]).*...
    sub_DNA(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    sub_DNA_Complement(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions)+...
    sub_DNA(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions));
MultiDim_PJSMTDC.cRNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod(Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 1 length(Dvec) length(Cvec)]).*...
    sub_RNA(CProbes_Free,Tvec,Tref,Pset,Js_RNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_RNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5]);
MultiDim_PJSMTDC.cDNA_TargetSites_Bound_Func = @(CProbes_Free,Tvec,Tref,Pset,Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions) ...
    repmat(Keq_mod(Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dnat,conditions),[1 1 1 1 1 length(Dvec) length(Cvec)]).*...
    sub_DNA(CProbes_Free,Tvec,Tref,Pset,Js_DNA(Pset),Js_Sites(Pset),Mvec,Dvec,Cvec,cExpressionMatrix,Dnat,conditions).*...
    permute(repmat(CProbes_Free,[1 1 1 1 1 length(Js_DNA(Pset)) length(Js_Sites(Pset))]),[1 6 7 2 3 4 5]);

ModelSolvers.ModelSolverFunctions_7D = MultiDim_PJSMTDC;
ModelSolvers.ModelSolverFunctions_5D = MultiDim_PJSMC;
ModelSolvers.ModelSolverFunctions_linIndex = linearIndexed;
ModelSolvers.ModelSolverFunctions_superlinIndex = superlinearIndexed;

if (isfield(settings,'EquilibriumThermodynamic_ModelNames'))
    EquilibriumThermodynamic_ModelNames = settings.EquilibriumThermodynamic_ModelNames;
else
    EquilibriumThermodynamic_ModelNames = {};
end
if (isfield(settings,'AssociationThermodynamic_ModelNames'))
    AssociationThermodynamic_ModelNames = settings.AssociationThermodynamic_ModelNames;
else
    AssociationThermodynamic_ModelNames = {};
end
if (isfield(settings,'DisassociationThermodynamic_ModelNames'))
    DisassociationThermodynamic_ModelNames = settings.DisassociationThermodynamic_ModelNames;
else
    DisassociationThermodynamic_ModelNames = {};
end
if (isfield(settings,'EquilibriumThermodynamic_MainPars'))
    EquilibriumThermodynamic_MainPars = settings.EquilibriumThermodynamic_MainPars;
else
    EquilibriumThermodynamic_MainPars = NoFieldDefaultParameterValue('EquilibriumThermodynamic_MainPars');
end

if (isfield(settings,'AssociationThermodynamic_MainPars'))
    AssociationThermodynamic_MainPars = settings.AssociationThermodynamic_MainPars;
else
    AssociationThermodynamic_MainPars = NoFieldDefaultParameterValue('AssociationThermodynamic_MainPars');
end
if (isfield(settings,'DisassociationThermodynamic_MainPars'))
    DisassociationThermodynamic_MainPars = settings.DisassociationThermodynamic_MainPars;
else
    DisassociationThermodynamic_MainPars = NoFieldDefaultParameterValue('DisassociationThermodynamic_MainPars');
end
if (isfield(settings,'EquilibriumHeatCapacity_ModelNames'))
    EquilibriumHeatCapacity_ModelNames = settings.EquilibriumHeatCapacity_ModelNames;
else
    EquilibriumHeatCapacity_ModelNames = {};
end
if (isfield(settings,'AssociationHeatCapacity_ModelNames'))
    AssociationHeatCapacity_ModelNames = settings.DisassociationHeatCapacity_ModelNames;
else
    AssociationHeatCapacity_ModelNames = {};
end
if (isfield(settings,'DisassociationHeatCapacity_ModelNames'))
    DisassociationHeatCapacity_ModelNames = settings.DisassociationHeatCapacity_ModelNames;
else
    DisassociationHeatCapacity_ModelNames = {};
end
if isfield(settings,'EquilibriumHeatCapacity_ModelPars')
    EquilibriumHeatCapacity_ModelPars = settings.EquilibriumHeatCapacity_ModelPars;
else
    EquilibriumHeatCapacity_ModelPars = {};
end
if isfield(settings,'AssociationHeatCapacity_ModelPars')
    AssociationHeatCapacity_ModelPars = settings.DisassociationHeatCapacity_ModelPars;
else
    AssociationHeatCapacity_ModelPars = {};
end
if isfield(settings,'DisassociationHeatCapacity_ModelPars')
    DisassociationHeatCapacity_ModelPars = settings.DisassociationHeatCapacity_ModelPars;
else
    DisassociationHeatCapacity_ModelPars = {};
end
if (isfield(settings,'EquilibriumThermodynamic_Additional_Pars'))
    EquilibriumThermodynamic_Additional_Pars = settings.EquilibriumThermodynamic_Additional_Pars;
else
    EquilibriumThermodynamic_Additional_Pars = NoFieldDefaultParameterValue('EquilibriumThermodynamic_Additional_Pars');
end
equilibrium_sequence_duplexes_thermo_generator_struct = struct();
association_sequence_duplexes_thermo_generator_struct = struct();
dissociation_sequence_duplexes_thermo_generator_struct = struct();
for model = 1:length(EquilibriumThermodynamic_MainPars)
    ParFile = [EquilibriumThermodynamic_MainPars(model) EquilibriumThermodynamic_Additional_Pars{model}];
    ParFile = ParFile(~cellfun(@isempty,ParFile));
    equilibrium_sequence_duplexes_thermo_generator_struct.Model{model} = ReadThermodynamicModel(ParFile);
    equilibrium_sequence_duplexes_thermo_generator_struct.Model{model}.Name =  EquilibriumThermodynamic_ModelNames{model};
end
equilibrium_sequence_duplexes_thermo_generator_structure = struct2table([equilibrium_sequence_duplexes_thermo_generator_struct.Model{:}], 'AsArray', true);
for model = 1:length(AssociationThermodynamic_MainPars)
    association_sequence_duplexes_thermo_generator_struct.Model{model} = ReadThermodynamicModel(AssociationThermodynamic_MainPars(model));
    association_sequence_duplexes_thermo_generator_struct.Model{model}.Name =  AssociationThermodynamic_ModelNames{model};
end
association_sequence_duplexes_thermo_generator_structure = struct2table([association_sequence_duplexes_thermo_generator_struct.Model{:}], 'AsArray', true);
for model = 1:length(DisassociationThermodynamic_MainPars)
    dissociation_sequence_duplexes_thermo_generator_struct.Model{model} = ReadThermodynamicModel(DisassociationThermodynamic_MainPars(model));
    dissociation_sequence_duplexes_thermo_generator_struct.Model{model}.Name =  DisassociationThermodynamic_ModelNames{model};
end
dissociation_sequence_duplexes_thermo_generator_structure = struct2table([dissociation_sequence_duplexes_thermo_generator_struct.Model{:}], 'AsArray', true);

if (~isempty(EquilibriumHeatCapacity_ModelPars))
    sequence_duplexes_equilibriumCpModel = ReadThermodynamicModel(EquilibriumHeatCapacity_ModelPars);
    sequence_duplexes_equilibriumCpModel.Name = EquilibriumHeatCapacity_ModelNames;
else
    sequence_duplexes_equilibriumCpModel = struct();
end
if (~isempty(AssociationHeatCapacity_ModelPars))
    sequence_duplexes_associationCpModel = ReadThermodynamicModel(AssociationHeatCapacity_ModelPars);
    sequence_duplexes_associationCpModel.Name = AssociationHeatCapacity_ModelNames;
else
    sequence_duplexes_associationCpModel = struct();
end
if (~isempty(DisassociationHeatCapacity_ModelPars))
    sequence_duplexes_disassociationCpModel = ReadThermodynamicModel(DisassociationHeatCapacity_ModelPars);
    sequence_duplexes_disassociationCpModel.Name = DisassociationHeatCapacity_ModelNames;
else
    sequence_duplexes_disassociationCpModel = struct();
end
sequence_duplexes_thermo_generator_structures = struct();
sequence_duplexes_thermo_generator_structures.equilibrium = equilibrium_sequence_duplexes_thermo_generator_structure; clear equilibrium_sequence_duplexes_thermo_generator_structure
sequence_duplexes_thermo_generator_structures.association = association_sequence_duplexes_thermo_generator_structure; clear association_sequence_duplexes_thermo_generator_structure
sequence_duplexes_thermo_generator_structures.dissociation = dissociation_sequence_duplexes_thermo_generator_structure; clear dissociation_sequence_duplexes_thermo_generator_structure
sequence_duplexes_thermo_generator_structures.equilibrium_heat_capacity = sequence_duplexes_equilibriumCpModel; clear sequence_duplexes_equilibriumCpModel
sequence_duplexes_thermo_generator_structures.association_heat_capacity = sequence_duplexes_associationCpModel; clear sequence_duplexes_associationCpModel
sequence_duplexes_thermo_generator_structures.dissociation_heat_capacity = sequence_duplexes_disassociationCpModel; clear sequence_duplexes_disassociationCpModel
SaltRef_eq  = CATnWrapper(arrayfun(@(x) sequence_duplexes_thermo_generator_structures.equilibrium.Numeric(x).ReferenceSalt,1:numel(sequence_duplexes_thermo_generator_structures.equilibrium.Numeric),'Un',0),2);
clear sequence_duplexes_thermo_generator_structures

%Model Reference Salt Concentration
conditions = struct();
conditions.SaltRef_eq = SaltRef_eq;
conditions.Nbps_eq = Nbps_eq; clear Nbps_eq
conditions.Nbpd_eq = Nbpd_eq; clear Nbpd_eq
conditions.Nbp_mod = Nbp_mod; clear Nbp_mod
conditions.Nbp_Complement = Nbp_Complement; clear Nbp_Complement
conditions.GCFracs_eq = GCFractions_eq; clear GCFractions_eq
conditions.GCFracd_eq = GCFractiond_eq; clear GCFractiond_eq
conditions.GCFrac_mod = GCFraction_mod; clear GCFraction_mod
conditions.GCFrac_Complement = GCFraction_Complement; clear GCFraction_Complement
conditions.dHs_eq = dHs_eq; clear dHs_eq
conditions.dHd_eq = dHd_eq; clear dHd_eq
conditions.dHeq_mod = dHeq_mod; clear dHeq_mod
conditions.dHeq_Complement = dHeq_Complement; clear dHeq_Complement
conditions.dSs_eq = dSs_eq; clear dSs_eq
conditions.dSd_eq = dSd_eq; clear dSd_eq
conditions.dSeq_mod = dSeq_mod; clear dSeq_mod
conditions.dSeq_Complement = dSeq_Complement; clear dSeq_Complement
conditions.dCps_eq = dCps_eq; clear dCps_eq
conditions.dCpd_eq = dCpd_eq; clear dCpd_eq
conditions.dCp_mod = dCp_mod; clear dCp_mod
conditions.dCp_Complement = dCp_Complement; clear dCp_Complement

ModelSolvers.conditions = conditions; clear conditions
ModelSolvers.state = state;

ModelSolvers.conditions.Nbps_eq = repmat(ModelSolvers.conditions.Nbps_eq,[1 1 1 length(EquilibriumThermodynamic_MainPars)]);
ModelSolvers.conditions.Nbpd_eq = repmat(ModelSolvers.conditions.Nbpd_eq,[1 1 1 length(EquilibriumThermodynamic_MainPars)]);
ModelSolvers.conditions.Nbp_mod = repmat(ModelSolvers.conditions.Nbp_mod,[1 1 1 length(EquilibriumThermodynamic_MainPars)]);
ModelSolvers.conditions.Nbp_Complement = repmat(ModelSolvers.conditions.Nbp_Complement,[1 1 1 length(EquilibriumThermodynamic_MainPars)]);


% PC0 = 50/10^-6;
% GuessConc = 10^-10;
% ProbeConc = PC0*ones(length(Pset),length(Mvec),length(Cvec));
% CProbes_Free0 = GuessConc*ones(length(Pset),length(Mvec),length(Cvec));
%
% tic
% test3 = sub_base_lind(CProbes_Free0,273.15+50,273.15+37,Pset,tsList_RNA,1:8,1:length(Cvec),6.5,conditions);
% toc
% tic
% test6 = sub_base_superlind(CProbes_Free0,273.15+50,273.15+37,ptsList_RNA,1:8,1:length(Cvec),6.5,conditions);
% toc
% isequaln(squeeze(test3),test6)
% tic
% test4 = sub_RNA_lind(CProbes_Free0,273.15+50,273.15+37,Pset,tsList_RNA,1:8,1:length(Cvec),ExpressionMatrix_CCLE_nTPM(:,Cvec),6.5,conditions);
% toc
% tic
% test7 = sub_RNA_superlind(CProbes_Free0,273.15+50,273.15+37,ptsList_RNA,1:8,1:length(Cvec),ExpressionMatrix_CCLE_nTPM(:,Cvec),6.5,conditions);
% toc
%  isequaln(test4,test7)
%  tic
% test5 = h_RNA_lind(CProbes_Free0,273.15+50,273.15+37,Pset,tsList_RNA,1:8,1:length(Cvec),ExpressionMatrix_CCLE_nTPM(:,Cvec),6.5,conditions);
% toc
% tic
% test8 = h_RNA_superlind(CProbes_Free0,273.15+50,273.15+37,ptsList_RNA,1:8,1:length(Cvec),ExpressionMatrix_CCLE_nTPM(:,Cvec),6.5,conditions);
% toc
% isequaln(test5,test8)

end