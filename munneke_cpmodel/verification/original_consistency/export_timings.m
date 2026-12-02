function export_timings
here=fileparts(mfilename('fullpath'));package=fileparts(fileparts(here));addpath(fullfile(package,'third_party','Munneke2023','Source Code','CircAdapt'));
global P
raw=load(fullfile(package,'third_party','Munneke2023','PRef.mat'),'P');Q=raw.P;
cases=cell(1,3);
for j=1:3
    P=Q;
    if j==2
        P.General.tCycle=1.;P.General.TimeFac=1.1;P.Patch.dT(3)=.025;
    elseif j==3
        P.General.TauAv=.19;P.Patch.dT(15:19)=[-.02 -.01 0 .01 .02];
    end
    TimingInit;SarcEf2Sf;
    cases{j}=struct('period_s',P.General.tCycle,'reference_period_s',P.General.tCycleRest,...
        'tau_av',P.General.TauAv,'time_fac',P.General.TimeFac,'patch_delay',P.Patch.dT,...
        'expected_time_act',P.Patch.TimeAct,'expected_activation_delay',P.Patch.Depolarization(1,:));
end
fid=fopen(fullfile(here,'original_timings.json'),'w','n','UTF-8');
fprintf(fid,'%s\n',jsonencode(struct('source','原TimingInit与SarcEf2Sf/Depolarization','cases',{[cases{:}]}),PrettyPrint=true));fclose(fid);
end
