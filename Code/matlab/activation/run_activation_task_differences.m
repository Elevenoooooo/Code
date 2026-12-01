function result = run_activation_task_differences(cfg)
%RUN_ACTIVATION_TASK_DIFFERENCES Contrast an already estimated second-level GLM.
% No design specification or model estimation is performed. New contrasts are
% calculated in a new output directory; source models/maps are never replaced.
% See docs/activation_task_differences.md for the input contracts and examples.
required={'spm_dir','hcpex_atlas','activation_task_differences_spm','activation_task_differences_root'};
for k=1:numel(required), assert(isfield(cfg,required{k})&&~isempty(cfg.(required{k})), 'Missing cfg.%s',required{k}); end
addpath(cfg.spm_dir); spm('defaults','fmri');
opt=struct('row_info_csv','','task_weights_csv','','roi_csv','', ...
    'contrast_prefix','Stim_gt_Fixation','pair_contrast_names',{{}}, ...
    'q',0.05,'min_cluster_voxels',20,'estimability_tolerance',1e-8,'reslice_atlas',true);
if isfield(cfg,'activation_task_differences_options')
    u=cfg.activation_task_differences_options;
    for f=fieldnames(u)'
        assert(isfield(opt,f{1}), 'Unknown task differences option: %s',f{1});
        opt.(f{1})=u.(f{1});
    end
end
assert(isscalar(opt.q)&&opt.q>0&&opt.q<1, 'q must lie between zero and one.');
assert(isscalar(opt.min_cluster_voxels)&&opt.min_cluster_voxels>=1&&mod(opt.min_cluster_voxels,1)==0,'Invalid cluster extent.');
outFile=java.io.File(char(cfg.activation_task_differences_root)); out=char(outFile.getCanonicalPath());
sourceFile=java.io.File(char(cfg.activation_task_differences_spm)); source=char(sourceFile.getCanonicalPath());
assert(exist(source,'file')==2, 'Missing source SPM.mat: %s',source);
if isfolder(out)
    listing=dir(out); listing=listing(~ismember({listing.name},{'.','..'}));
    assert(isempty(listing), 'Output directory is not empty. Choose a new directory: %s',out);
else
    mkdir(out);
end
try
    s=load(source,'SPM'); SPM=s.SPM; sourceDir=fileparts(source);
    tasks={'Safety','Vitality','Beauty','Imageability'}; pairs=nchoosek(1:4,2);
    pairNames=strcat(string(tasks(pairs(:,1)))',"_minus_",string(tasks(pairs(:,2)))');
    pairNames=pairNames(:);
    rowPath=char(opt.row_info_csv);
    if isempty(rowPath) && exist(fullfile(sourceDir,'FullModel_RowInfo.csv'),'file')
        rowPath=fullfile(sourceDir,'FullModel_RowInfo.csv');
    end
    rowInfo=table(); if ~isempty(rowPath), rowInfo=readtable(rowPath,'TextType','string'); end
    [C,origin]=resolve_task_contrasts(SPM,opt,tasks,pairs,rowInfo);
    audit=audit_activation_task_model(SPM,C,pairNames,rowInfo,opt.estimability_tolerance);
    writetable(audit.contrasts,fullfile(out,'Contrast_Audit.csv'));
    write_json(fullfile(out,'Model_Audit.json'),rmfield(audit,'contrasts'));
    design=table((1:size(SPM.xX.X,2))',string(SPM.xX.name(:)),'VariableNames',{'ColumnIndex','ColumnName'});
    writetable(design,fullfile(out,'Source_Design_Columns.csv'));
    if ~audit.passed
        error('urban_perception:InvalidTaskContrasts','Task contrasts failed audit: %s See %s',strjoin(audit.reasons,'; '),fullfile(out,'Model_Audit.json'));
    end
    assert(isfield(SPM,'Vbeta')&&~isempty(SPM.Vbeta)&&isfield(SPM,'VResMS')&&~isempty(SPM.VResMS), 'Source model has not been estimated.');
    assert(isfield(SPM,'xVol')&&isfield(SPM.xVol,'XYZ'), 'Source model lacks its estimated voxel mask.');
    modelDir=fullfile(out,'model_contrasts'); mkdir(modelDir);
    [SPM.Vbeta,betaPaths]=resolve_volumes(SPM.Vbeta,sourceDir,'Beta');
    [SPM.VResMS,residualPaths]=resolve_volumes(SPM.VResMS,sourceDir,'ResidualMeanSquare');
    resolvedPaths=[betaPaths;residualPaths];
    if isfield(SPM,'VM')&&~isempty(SPM.VM)
        [SPM.VM,maskPaths]=resolve_volumes(SPM.VM,sourceDir,'Mask');
        resolvedPaths=[resolvedPaths;maskPaths];
    end
    writetable(resolvedPaths,fullfile(out,'Input_Volume_Resolution.csv'));
    for b=1:numel(SPM.Vbeta)
        assert(isequal(SPM.Vbeta(b).dim,SPM.VResMS.dim)&& ...
            max(abs(SPM.Vbeta(b).mat(:)-SPM.VResMS.mat(:)))<1e-5, ...
            'Fitted beta/residual image grids differ.');
    end
    SPM.swd=modelDir;
    SPM.xCon=spm_FcUtil('Set','TaskMainEffect_F','F','c',C(:,1:3),SPM.xX.xKXs);
    for j=1:6
        SPM.xCon(end+1)=spm_FcUtil('Set',char(pairNames(j)),'T','c',C(:,j),SPM.xX.xKXs);
    end
    savedPwd=pwd; cleanup=onCleanup(@()cd(savedPwd)); cd(modelDir);
    save(fullfile(modelDir,'SPM.mat'),'SPM');
    SPM=spm_contrasts(SPM,1:7); save(fullfile(modelDir,'SPM.mat'),'SPM');
    cd(savedPwd); clear cleanup;
    V=spm_vol(fullfile(modelDir,SPM.xCon(1).Vspm.fname));
    F=spm_read_vols(V); T=zeros([size(F),6]);
    for j=1:6
        T(:,:,:,j)=spm_read_vols(spm_vol(fullfile(modelDir,SPM.xCon(j+1).Vspm.fname)));
    end
    [labels,rois]=read_roi_labels(cfg,opt,V,out);
    modelMask=false(size(F)); xyz=double(SPM.xVol.XYZ);
    assert(size(xyz,1)==3&&all(mod(xyz(:),1)==0),'Invalid fitted model voxel coordinates.');
    modelMask(sub2ind(size(F),xyz(1,:),xyz(2,:),xyz(3,:)))=true;
    resms=spm_read_vols(SPM.VResMS);
    valid=modelMask & ismember(labels,rois.ROI_ID) & isfinite(F) & F>=0 & isfinite(resms) & resms>0 & all(isfinite(T),4);
    assert(any(valid(:)), 'No valid voxels in the retained ROI union.');
    df1=double(SPM.xCon(1).eidf); df2=double(SPM.xX.erdf);
    assert(df1>0&&df2>0,'Invalid fitted F/T degrees of freedom.');
    pF=nan(size(F)); pF(valid)=betainc(df2./(df2+df1*F(valid)),df2/2,df1/2);
    qF=nan(size(F)); rows=cell(height(rois),7);
    for r=1:height(rois)
        sel=valid & labels==rois.ROI_ID(r); n=sum(sel(:));
        qF(sel)=bh_vector(pF(sel));
        meanF=NaN; fraction=NaN;
        if n>0, meanF=mean(F(sel)); fraction=mean(qF(sel)<opt.q); end
        rows(r,:)={rois.ROI_ID(r),char(rois.ROI(r)),n,meanF,sum(qF(sel)<opt.q),fraction,100*fraction};
    end
    omnibusSummary=cell2table(rows,'VariableNames',{'ROI_ID','ROI','N_TestedVoxels','Mean_F','N_FDRSignificant','FDR_Coverage','FDR_CoveragePercent'});
    writetable(omnibusSummary,fullfile(out,'Omnibus_ROI_Summary.csv'));
    maps=fullfile(out,'maps'); mkdir(maps);
    F(~valid)=NaN;
    write_map(V,F,fullfile(maps,'TaskMainEffect_F_stat.nii'),16);
    write_map(V,pF,fullfile(maps,'TaskMainEffect_F_p.nii'),64);
    write_map(V,qF,fullfile(maps,'TaskMainEffect_F_q_withinROI.nii'),64);
    write_map(V,uint8(qF<opt.q),fullfile(maps,'TaskMainEffect_F_sigmask.nii'),2);
    write_map(V,uint8(valid),fullfile(maps,'Analysis_VoxelMask.nii'),2);
    voxelIndices=find(valid); n=numel(voxelIndices); p6=zeros(n,6);
    for j=1:6
        tj=T(:,:,:,j); p6(:,j)=2*spm_Tcdf(-abs(tj(valid)),df2);
    end
    q6=bh_six(p6);
    summaryRows=cell(6,10); allClusterRows={};
    for j=1:6
        name=char(pairNames(j)); tj=T(:,:,:,j); tj(~valid)=NaN;
        p=nan(size(F)); q=p; p(valid)=p6(:,j); q(valid)=q6(:,j);
        sig=q<opt.q; display=false(size(sig)); clusterLabels=zeros(size(F)); clusterId=0;
        for direction=[1,-1]
            components=components26(sig & (direction.*tj>0));
            for k=1:numel(components)
                idx=components{k}; clusterId=clusterId+1; kept=numel(idx)>=opt.min_cluster_voxels;
                if kept, display(idx)=true; clusterLabels(idx)=clusterId; end
                [~,peak]=max(abs(tj(idx))); peakIdx=idx(peak);
                [ii,jj,kk]=ind2sub(size(F),peakIdx); mni=V.mat*[ii;jj;kk;1];
                peakROI=char(rois.ROI(rois.ROI_ID==labels(peakIdx)));
                dominantID=mode(labels(idx)); dominantROI=char(rois.ROI(rois.ROI_ID==dominantID));
                allClusterRows(end+1,:)={name,direction,clusterId,numel(idx),numel(idx)*abs(det(V.mat(1:3,1:3))),kept, ...
                    tj(peakIdx),p(peakIdx),q(peakIdx),mni(1),mni(2),mni(3),peakROI,dominantROI}; %#ok<AGROW>
            end
        end
        write_map(V,tj,fullfile(maps,[name '_T_stat.nii']),16);
        write_map(V,p,fullfile(maps,[name '_p.nii']),64);
        write_map(V,q,fullfile(maps,[name '_q_BH6.nii']),64);
        write_map(V,uint8(sig),fullfile(maps,[name '_sigmask_BH6.nii']),2);
        extentSuffix=sprintf('_k%d.nii',opt.min_cluster_voxels);
        write_map(V,uint8(display),fullfile(maps,[name '_displaymask' extentSuffix]),2);
        displayT=zeros(size(tj)); displayT(display)=tj(display);
        write_map(V,displayT,fullfile(maps,[name '_displayT' extentSuffix]),16);
        write_map(V,clusterLabels,fullfile(maps,[name '_display_cluster_labels.nii']),8);
        summaryRows(j,:)={tasks{pairs(j,1)},tasks{pairs(j,2)},df2,n,sum(sig(:)),sum(sig(:)&tj(:)>0),sum(sig(:)&tj(:)<0),sum(display(:)),sum(display(:)&tj(:)>0),sum(display(:)&tj(:)<0)};
    end
    summary=cell2table(summaryRows,'VariableNames',{'TaskA','TaskB','ResidualDF','N_TestedVoxels','N_BH6Significant','N_Positive','N_Negative','N_Displayed','N_DisplayedPositive','N_DisplayedNegative'});
    writetable(summary,fullfile(out,'Pairwise_Summary.csv'));
    names={'Contrast','Direction','Cluster_ID','N_Voxels','Volume_mm3','Displayed','Peak_T','Peak_P','Peak_Q_BH6','Peak_MNI_X','Peak_MNI_Y','Peak_MNI_Z','Peak_ROI','Dominant_ROI'};
    if isempty(allClusterRows)
        clusters=cell2table(cell(0,numel(names)),'VariableNames',names);
        clusters.Displayed=false(0,1);
    else
        clusters=cell2table(allClusterRows,'VariableNames',names);
    end
    writetable(clusters,fullfile(out,'Clusters_AllExtents.csv'));
    writetable(clusters(clusters.Displayed==true,:),fullfile(out,'Clusters_Displayed.csv'));
    coef=array2table(C,'VariableNames',cellstr(pairNames)); coef.ColumnIndex=(1:size(C,1))'; coef.ColumnName=string(SPM.xX.name(:));
    writetable(coef,fullfile(out,'Applied_Contrast_Weights.csv'));
    inputInfo=dir(source);
    provenance=struct('source_spm',source,'source_bytes',inputInfo.bytes,'source_modified',inputInfo.date, ...
        'contrast_source',origin,'row_info_csv',rowPath,'task_weights_csv',char(opt.task_weights_csv), ...
        'n_tested_voxels',n,'omnibus_df1',df1,'residual_df',df2,'omnibus_FDR_family','voxels within each ROI', ...
        'pairwise_FDR_family','six two-sided task comparisons at each voxel','q',opt.q, ...
        'cluster_connectivity',26,'cluster_min_voxels',opt.min_cluster_voxels,'model_reestimated',false,'options',opt);
    write_json(fullfile(out,'Analysis_Provenance.json'),provenance);
    result=struct('output_dir',out,'audit',audit,'omnibus',omnibusSummary,'pairwise',summary,'clusters',clusters);
catch ME
    fid=fopen(fullfile(out,'FAILED.txt'),'w');
    if fid>=0, fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off')); fclose(fid); end
    rethrow(ME);
end
end

function [C,origin]=resolve_task_contrasts(SPM,opt,tasks,pairs,rowInfo)
p=size(SPM.xX.X,2);
if ~isempty(opt.task_weights_csv)
    W=readtable(opt.task_weights_csv,'TextType','string');
    assert(all(ismember({'Task','Weight'},W.Properties.VariableNames)),'Weights require Task and Weight.');
    assert(all(ismember(string(W.Task),tasks)),'Unexpected task names in weights.');
    assert(all(ismember(tasks,string(W.Task))),'Weights must define all four tasks.');
    C4=zeros(p,4);
    for i=1:height(W)
        if ismember('ColumnName',W.Properties.VariableNames)&&strlength(W.ColumnName(i))>0
            col=find(string(SPM.xX.name(:))==W.ColumnName(i));
            assert(numel(col)==1,'Parameter name not unique/found: %s',W.ColumnName(i));
        else
            assert(ismember('ColumnIndex',W.Properties.VariableNames),'Weights require ColumnName or ColumnIndex.');
            col=double(W.ColumnIndex(i)); assert(isscalar(col)&&col>=1&&col<=p&&mod(col,1)==0,'Invalid parameter index.');
        end
        ti=find(strcmp(tasks,W.Task(i))); C4(col,ti)=C4(col,ti)+double(W.Weight(i));
    end
    C=C4(:,pairs(:,1))-C4(:,pairs(:,2)); origin='explicit four-task parameter weight table';
else
    assert(~isempty(rowInfo),'Auto named-contrast mode requires row_info_csv to verify task semantics. Supply row info or explicit task_weights_csv.');
    assert(isfield(SPM,'xCon')&&~isempty(SPM.xCon),'Source has no named contrasts. Supply task_weights_csv.');
    sourceNames=string({SPM.xCon.name}); C=zeros(p,6);
    for j=1:6
        if ~isempty(opt.pair_contrast_names)
            assert(numel(opt.pair_contrast_names)==6,'pair_contrast_names must have six names in canonical order.');
            requested=string(opt.pair_contrast_names{j});
        else
            requested=string(opt.contrast_prefix)+"_"+tasks{pairs(j,1)}+"_gt_"+tasks{pairs(j,2)};
        end
        idx=find(sourceNames==requested);
        assert(numel(idx)==1,'Exactly one named source contrast required: %s',requested);
        assert(strcmp(SPM.xCon(idx).STAT,'T'),'Pairwise source contrast must be T: %s',requested);
        c=full(double(SPM.xCon(idx).c)); assert(isequal(size(c),[p,1]),'Invalid source contrast dimensions.');
        C(:,j)=c;
    end
    origin='six named T contrasts, validated against the fitted design and row manifest';
end
end

function [volumes,resolution]=resolve_volumes(volumes,sourceDir,role)
resolved=cell(size(volumes));
rows=cell(numel(volumes),4);
for k=1:numel(volumes)
    original=volumes(k).fname; f=original; fallback=false;
    originalFile=java.io.File(f);
    if ~originalFile.isAbsolute(), f=fullfile(sourceDir,f); end
    if ~isfile(f)
        [~,name,ext]=fileparts(f); relocated=fullfile(sourceDir,[name ext]);
        assert(isfile(relocated),'Cannot find fitted-model image: %s',volumes(k).fname); f=relocated;
        fallback=true;
    end
    file=java.io.File(f); f=char(file.getCanonicalPath());
    frame=1;
    if isfield(volumes(k),'n')&&~isempty(volumes(k).n), frame=volumes(k).n(1); end
    % Reopen the header as well as resolving fname: a saved SPM private NIfTI
    % object can still point at the old data location after a model is moved.
    resolved{k}=spm_vol(sprintf('%s,%d',f,frame));
    assert(numel(resolved{k})==1,'Expected a single parameter/residual volume.');
    rows(k,:)={role,original,f,fallback};
end
volumes=reshape([resolved{:}],size(volumes));
resolution=cell2table(rows,'VariableNames',{'Role','SavedPath','ResolvedPath','RelocationFallback'});
end

function [labels,rois]=read_roi_labels(cfg,opt,V,out)
roiPath=char(opt.roi_csv);
if isempty(roiPath)
    assert(isfield(cfg,'code_root'),'Set options.roi_csv or cfg.code_root.');
    roiPath=fullfile(cfg.code_root,'config','roi_definitions.csv');
end
rois=readtable(roiPath,'TextType','string');
assert(all(ismember({'ROI_ID','ROI','Retained15'},rois.Properties.VariableNames)), 'ROI table requires ROI_ID,ROI,Retained15.');
rois=rois(ismember(lower(string(rois.Retained15)),["true","1"]),:);
assert(height(rois)==15&&numel(unique(rois.ROI_ID))==15,'Exactly 15 distinct retained ROIs required.');
A=spm_vol(cfg.hcpex_atlas);
same=isequal(A.dim,V.dim)&&max(abs(A.mat(:)-V.mat(:)))<1e-5;
if same, labels=round(spm_read_vols(A));
else
    assert(opt.reslice_atlas,'Atlas and model grids differ; set reslice_atlas=true for explicit nearest-neighbour label sampling.');
    [x,y,z]=ndgrid(1:V.dim(1),1:V.dim(2),1:V.dim(3));
    ijk=A.mat\(V.mat*[x(:)';y(:)';z(:)';ones(1,numel(x))]);
    labels=reshape(round(spm_sample_vol(A,ijk(1,:),ijk(2,:),ijk(3,:),0)),V.dim);
end
assert(all(isfinite(labels(:))),'Atlas contains nonfinite labels.');
write_map(V,labels,fullfile(out,'ROI_Labels_FunctionalGrid.nii'),8);
end

function q=bh_vector(p)
p=p(:); m=numel(p); q=p; if m==0, return; end
assert(all(isfinite(p)&p>=0&p<=1),'Invalid probabilities.');
[s,order]=sort(p); v=min(1,flipud(cummin(flipud(s.*m./(1:m)')))); q(order)=v;
end

function q=bh_six(p)
assert(size(p,2)==6&&all(isfinite(p(:)))&&all(p(:)>=0&p(:)<=1),'Six finite probabilities required per voxel.');
[s,order]=sort(p,2); v=s.*(6./(1:6)); v=fliplr(cummin(fliplr(v),2)); v=min(v,1);
q=zeros(size(p)); rows=(1:size(p,1))';
for j=1:6, q(sub2ind(size(p),rows,order(:,j)))=v(:,j); end
end

function comps=components26(mask)
% Use Image Processing Toolbox when available; otherwise flood-fill exactly
% the same face/edge/corner neighbourhood without any toolbox requirement.
if exist('bwconncomp','file')==2
    cc=bwconncomp(mask,26); comps=cc.PixelIdxList; return;
end
d=size(mask); d(end+1:3)=1; remaining=mask; comps={};
[a,b,c]=ndgrid(-1:1,-1:1,-1:1); delta=[a(:),b(:),c(:)]; delta(all(delta==0,2),:)=[];
queue=zeros(nnz(mask),1);
while any(remaining(:))
    seed=find(remaining,1); first=1; last=1; queue(1)=seed; remaining(seed)=false;
    while first<=last
        cur=queue(first); first=first+1; [i,j,k]=ind2sub(d,cur);
        xyz=delta+[i,j,k]; inside=all(xyz>=1,2)&all(xyz<=d,2); xyz=xyz(inside,:);
        next=sub2ind(d,xyz(:,1),xyz(:,2),xyz(:,3)); next=next(remaining(next));
        remaining(next)=false; queue(last+(1:numel(next)))=next; last=last+numel(next);
    end
    comps{end+1}=queue(1:last); %#ok<AGROW>
end
end

function write_map(V,data,path,datatype)
V.fname=path; V.dt=[datatype,0]; V.pinfo=[1;0;0]; V.descrip='Existing-model task contrast analysis'; spm_write_vol(V,data);
end

function write_json(path,value)
fid=fopen(path,'w','n','UTF-8'); assert(fid>=0,'Cannot write %s',path);
cleanup=onCleanup(@()fclose(fid)); fprintf(fid,'%s',jsonencode(value,'PrettyPrint',true));
end
