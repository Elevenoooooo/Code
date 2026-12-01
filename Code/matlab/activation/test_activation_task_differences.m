function test_activation_task_differences(codeRoot,spmDir,testRoot)
%TEST_ACTIVATION_TASK_DIFFERENCES Small synthetic SPM integration checks.
% Creates a 32-observation, 8x8x8-voxel fixture, never uses study brain data.
if nargin<1, codeRoot=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
if nargin<2, spmDir=getenv('SPM_DIR'); end
if nargin<3, testRoot=tempname; end
assert(~isfolder(testRoot),'Choose a new test directory.'); mkdir(testRoot);
addpath(genpath(fullfile(codeRoot,'matlab'))); addpath(fullfile(codeRoot,'config')); addpath(spmDir);
spm('defaults','fmri'); spm_jobman('initcfg'); rng(5031);
sourceDir=fullfile(testRoot,'source'); mkdir(sourceDir); imageDir=fullfile(testRoot,'images'); mkdir(imageDir);
tasks={'Safety','Vitality','Beauty','Imageability'};
pairs=nchoosek(1:4,2); dims=[8,8,8]; [xx,~,~]=ndgrid(1:8,1:8,1:8); signField=ones(dims); signField(xx>4)=-1;
V=struct('fname','','dim',dims,'dt',[16 0],'mat',diag([2 2 2 1]),'pinfo',[1;0;0],'descrip','Synthetic verification only');
roiIds=setdiff(1:17,[10,17]); atlas=zeros(dims);
for r=1:15, atlas(floor((r-1)*numel(atlas)/15)+1:floor(r*numel(atlas)/15))=roiIds(r); end
V.fname=fullfile(testRoot,'atlas.nii'); spm_write_vol(V,atlas);
fblock.fac(1)=struct('name','Subject','dept',0,'variance',0,'gmsca',0,'ancova',0);
fblock.fac(2)=struct('name','GroupTaskCell','dept',1,'variance',0,'gmsca',0,'ancova',0);
fblock.maininters={struct('fmain',struct('fnum',1)),struct('fmain',struct('fnum',2))};
rows=cell(32,6); row=0;
for s=1:8
    g=ceil(s/2); scans=cell(4,1);
    for t=1:4
        row=row+1; V.fname=fullfile(imageDir,sprintf('subject%02d_task%d.nii',s,t));
        data=100+s+signField.*((5-2*t)*2)+randn(dims).*0.3;
        spm_write_vol(V,data); scans{t}=[V.fname ',1'];
        rows(row,:)={row,sprintf('Group%d_S%02d',g,s),sprintf('Group%d',g),tasks{t},g,t};
    end
    fblock.fsuball.fsubject(s).scans=scans;
    fblock.fsuball.fsubject(s).conds=((g-1)*4+(1:4))';
end
rowInfo=cell2table(rows,'VariableNames',{'ScanIndex','SubjectKey','Group','Task','GroupLevel','TaskLevel'});
rowPath=fullfile(sourceDir,'FullModel_RowInfo.csv'); writetable(rowInfo,rowPath);
job.dir={sourceDir}; job.des.fblock=fblock;
job.cov=struct('c',{},'cname',{},'iCFI',{},'iCC',{});
job.masking.tm.tm_none=1; job.masking.im=0; job.masking.em={''};
job.globalc.g_omit=1; job.globalm.gmsca.gmsca_no=1; job.globalm.glonorm=1;
matlabbatch={}; matlabbatch{1}.spm.stats.factorial_design=job;
spm_jobman('run',matlabbatch);
matlabbatch={}; matlabbatch{1}.spm.stats.fmri_est.spmmat={fullfile(sourceDir,'SPM.mat')};
matlabbatch{1}.spm.stats.fmri_est.method.Classical=1; spm_jobman('run',matlabbatch);
loaded=load(fullfile(sourceDir,'SPM.mat')); SPM=loaded.SPM;
% Relative filenames must resolve against the source model, never the caller's
% current directory. A deliberately wrong same-named file is placed in cwd.
for b=1:numel(SPM.Vbeta)
    [~,name,ext]=fileparts(SPM.Vbeta(b).fname); SPM.Vbeta(b).fname=[name ext];
end
[~,name,ext]=fileparts(SPM.VResMS.fname); SPM.VResMS.fname=[name ext];
save(fullfile(sourceDir,'SPM.mat'),'SPM');
decoyDir=fullfile(testRoot,'cwd_collision'); mkdir(decoyDir);
V.fname=fullfile(decoyDir,SPM.Vbeta(1).fname); spm_write_vol(V,ones(dims).*1e8);
previousPwd=pwd; pwdCleanup=onCleanup(@()cd(previousPwd)); cd(decoyDir);
weights={}; C4=zeros(size(SPM.xX.X,2),4);
for g=1:4
    for t=1:4
        target=double(rowInfo.GroupLevel==g & rowInfo.TaskLevel==t);
        names=string(SPM.xX.name(:)); candidates=find(startsWith(lower(names),'grouptaskcell'));
        col=candidates(max(abs(SPM.xX.X(:,candidates)-target),[],1)<1e-8); assert(numel(col)==1);
        weights(end+1,:)={tasks{t},char(names(col)),0.25}; %#ok<AGROW>
        C4(col,t)=0.25;
    end
end
C=C4(:,pairs(:,1))-C4(:,pairs(:,2));
audit=audit_activation_task_model(SPM,C,[],rowInfo); assert(audit.passed);
weightsPath=fullfile(testRoot,'task_weights.csv'); writetable(cell2table(weights,'VariableNames',{'Task','ColumnName','Weight'}),weightsPath);
before=read_binary(fullfile(sourceDir,'SPM.mat'));
cfg=study_config(testRoot,fullfile(testRoot,'derivatives'));
cfg.spm_dir=spmDir; cfg.hcpex_atlas=fullfile(testRoot,'atlas.nii');
cfg.activation_task_differences_spm=fullfile(sourceDir,'SPM.mat');
cfg.activation_task_differences_root=fullfile(testRoot,'output');
cfg.activation_task_differences_options=struct('task_weights_csv',weightsPath,'row_info_csv',rowPath);
result=run_activation_task_differences(cfg);
assert(isequal(before,read_binary(fullfile(sourceDir,'SPM.mat'))),'Source SPM.mat changed.');
resolved=readtable(fullfile(cfg.activation_task_differences_root,'Input_Volume_Resolution.csv'),'TextType','string');
expectedFile=java.io.File(fullfile(sourceDir,SPM.Vbeta(1).fname)); expectedPath=string(expectedFile.getCanonicalPath());
assert(resolved.ResolvedPath(1)==expectedPath,'A cwd decoy file was incorrectly selected.');
assert(height(result.omnibus)==15&&height(result.pairwise)==6);
assert(all(result.pairwise.N_Displayed<=result.pairwise.N_BH6Significant));
assert(all(result.clusters.N_Voxels(result.clusters.Displayed)>=20));
assert(any(result.clusters.Direction==1)&&any(result.clusters.Direction==-1));
maps=fullfile(cfg.activation_task_differences_root,'maps');
labels=spm_read_vols(spm_vol(fullfile(cfg.activation_task_differences_root,'ROI_Labels_FunctionalGrid.nii')));
pF=spm_read_vols(spm_vol(fullfile(maps,'TaskMainEffect_F_p.nii')));
qF=spm_read_vols(spm_vol(fullfile(maps,'TaskMainEffect_F_q_withinROI.nii')));
for id=roiIds
    selected=labels==id & isfinite(pF); reference=reference_bh(pF(selected));
    assert(max(abs(reference-qF(selected)))<1e-10,'ROI BH mismatch.');
end
p=zeros(numel(atlas),6); q=p;
for j=1:6
    stem=[tasks{pairs(j,1)} '_minus_' tasks{pairs(j,2)}];
    pv=spm_read_vols(spm_vol(fullfile(maps,[stem '_p.nii']))); p(:,j)=pv(:);
    qv=spm_read_vols(spm_vol(fullfile(maps,[stem '_q_BH6.nii']))); q(:,j)=qv(:);
end
for v=1:size(p,1)
    if all(isfinite(p(v,:))), assert(max(abs(reference_bh(p(v,:)')'-q(v,:)))<1e-10,'BH6 mismatch.'); end
end
% Reproduce the Subject-shifted design using SPM's actual subject insertion.
badBlock=fblock;
for s=1:8
    badBlock.fsuball.fsubject(s).conds=[repmat(s,4,1),fblock.fsuball.fsubject(s).conds];
end
[I,~,~]=spm_design_within_subject(badBlock,struct('c',{}));
[H,Hnames,B,Bnames]=spm_design_flexible(badBlock,I);
badSPM=SPM; badSPM.xX.X=[H B]; badSPM.xX.name=[Hnames;Bnames]; badSPM.xX.xKXs=spm_sp('Set',badSPM.xX.X); badSPM.xX.erdf=24;
badC=zeros(size(badSPM.xX.X,2),6); badC(1:6,:)=eye(6);
badAudit=audit_activation_task_model(badSPM,badC,[],rowInfo);
assert(~badAudit.passed&&badAudit.group_task_columns_duplicating_subject>0,'Subject duplication was not rejected.');
% An explicitly non-estimable contrast must be rejected, even without labels.
[~,~,Vnull]=svd(badSPM.xX.X); rankX=rank(badSPM.xX.X); nullC=repmat(Vnull(:,rankX+1),1,6);
nullAudit=audit_activation_task_model(badSPM,nullC,[],table()); assert(~nullAudit.passed);
% Named mode must verify orientation/semantics rather than trusting labels.
model=load(fullfile(cfg.activation_task_differences_root,'model_contrasts','SPM.mat')); named=model.SPM;
for j=1:6, named.xCon(j+1).name=sprintf('Stim_gt_Fixation_%s_gt_%s',tasks{pairs(j,1)},tasks{pairs(j,2)}); end
namedSource=fullfile(testRoot,'named_source'); mkdir(namedSource); SPM=named; save(fullfile(namedSource,'SPM.mat'),'SPM');
cfg.activation_task_differences_spm=fullfile(namedSource,'SPM.mat'); cfg.activation_task_differences_root=fullfile(testRoot,'named_output');
cfg.activation_task_differences_options=struct('row_info_csv',rowPath);
namedResult=run_activation_task_differences(cfg); assert(namedResult.audit.passed);
fprintf('PASS: fitted-model reuse, source preservation, 15 ROI FDR, BH6, signed k20, semantic/estimability guards. Fixture: %s\n',testRoot);
cd(previousPwd); clear pwdCleanup;
end

function b=read_binary(path)
fid=fopen(path,'rb'); cleanup=onCleanup(@()fclose(fid)); b=fread(fid,Inf,'*uint8');
end

function q=reference_bh(p)
[s,idx]=sort(p(:)); m=numel(s); q=zeros(m,1);
for r=1:m, q(idx(r))=min([1;s(r:end).*m./(r:m)']); end
end
