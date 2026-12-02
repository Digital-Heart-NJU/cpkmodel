function generate_reference(pkg)
% 直接执行原ArtVenAdapt/TubeAdapt(Diameter)，不跑联合模型。
if nargin<1, pkg=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
src=fullfile(pkg,'third_party','Munneke2023','Source Code','CircAdapt');addpath(src);
set(0,'DefaultFigureVisible','off');
s=load(fullfile(pkg,'third_party','Munneke2023','PRef.mat')); O=s.P;
J=jsondecode(fileread(fullfile(pkg,'data','original_circulation.json')));
ti=J.provenance.source_tube_indices0'+1;
rows=round(linspace(1,numel(O.t),13));
global P;
F.description='原生MATLAB ArtVenAdapt(All,Diameter)与TubeAdapt(All,Diameter)；源Get/ArtVenV2p原封调用；不运行整模型。';
F.source_sha256=J.provenance.sha256;F.cases=cell(1,3);
for ic=1:3
 P.General=O.General;P.ArtVen=O.ArtVen;
 P.Cavity.V=O.Cavity.V(rows,1:10);P.ArtVen.q=O.ArtVen.q(rows,:);
 P.Cavity.pTrans=zeros(numel(rows),10);P.Cavity.A=P.Cavity.pTrans;P.Cavity.Z=P.Cavity.pTrans;
 P.Tube.Name=J.Tube.Name';P.Tube.n=8;
 fields={'Len','p0','A0','AWall','k'};
 for j=1:numel(fields),f=fields{j};P.Tube.(f)=O.Tube.(f)(ti);end
 fields={'V','A','pTrans','qProx','qDist','ZL','ZR'};
 for j=1:numel(fields),f=fields{j};P.Tube.(f)=O.Tube.(f)(rows,ti);end
 fields={'vImpact','vFlowMean','WallStress'};
 for j=1:numel(fields),f=fields{j};P.Tube.Adapt.(f)=O.Tube.Adapt.(f)(ti);end
 if ic==2
  P.Cavity.V=bsxfun(@times,P.Cavity.V,[.8,.25,1.2,.2,1.05,.3,.9,1.1,.95,.7]);
  signflow=[1,-.4,1,-.8,1,-.2,1,-.5,1,-.3,1,-.7,1]';
  P.ArtVen.q=bsxfun(@times,P.ArtVen.q,signflow);
  P.Tube.qProx=bsxfun(@times,P.Tube.qProx,signflow);
  P.Tube.qDist=bsxfun(@times,P.Tube.qDist,signflow*.7);
  P.Tube.pTrans=bsxfun(@times,P.Tube.pTrans,[1,1,1,1,-1,-1,-1,-1]);
 elseif ic==3
  P.Cavity.V=bsxfun(@times,P.Cavity.V,[1.15,.6,.8,.5,1.1,.8,1.3,.65,1.05,.95]);
  P.ArtVen.q=-1.2*P.ArtVen.q;
  P.Tube.qProx=-.75*P.Tube.qProx;P.Tube.qDist=-1.25*P.Tube.qDist;
  P.Tube.A=1.3*P.Tube.A;P.Tube.V=1.3*P.Tube.V;
  P.Tube.pTrans=bsxfun(@times,P.Tube.pTrans,linspace(.3,2,8));
 end
 ArtVenV2p;
 I.av_V=P.Cavity.V;I.av_q=P.ArtVen.q;I.tube_V=P.Tube.V;
 I.tube_q_prox=P.Tube.qProx;I.tube_q_dist=P.Tube.qDist;I.tube_area=P.Tube.A;
 I.tube_ptrans=P.Tube.pTrans;I.tube_impedance=.5*(P.Tube.ZL+P.Tube.ZR);
 ArtVenAdapt('All','Diameter');TubeAdapt('All','Diameter');
 E.av_p0=P.ArtVen.p0;E.av_a0=P.ArtVen.A0;E.tube_p0=P.Tube.p0;E.tube_a0=P.Tube.A0;
 E.vessel_V=[P.Cavity.V(end,:),P.Tube.V(end,:)];
 F.cases{ic}=struct('name',['case_',num2str(ic)],'input',I,'expected',E);
end
file=fullfile(pkg,'verification','vascular_adaptation','matlab_reference.json');
f=fopen(file,'w','n','UTF-8');fwrite(f,jsonencode(F,'PrettyPrint',true),'char');fclose(f);
disp(['独立MATLAB参考已生成：',file]);
end
