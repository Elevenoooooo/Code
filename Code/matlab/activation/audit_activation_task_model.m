function audit = audit_activation_task_model(SPM, C, contrastNames, rowInfo, tolerance)
%AUDIT_ACTIVATION_TASK_MODEL Check task contrasts without fitting a model.
% C is parameter-by-contrast, in the order S-V,S-B,S-I,V-B,V-I,B-I.
% rowInfo (optional table) contains ScanIndex, Group and Task. With rowInfo,
% named contrasts are checked against equal-group task means in the fitted X.
% The original SPM structure and files are never changed by this function.
if nargin < 3 || isempty(contrastNames), contrastNames = compose('Contrast%d',1:size(C,2)); end
if nargin < 4, rowInfo = table(); end
if nargin < 5, tolerance = 1e-8; end
X = full(double(SPM.xX.X));
assert(all(isfinite(X(:))), 'Design contains nonfinite values.');
assert(size(C,1)==size(X,2), 'Contrast rows must match design columns.');
assert(all(isfinite(C(:))), 'Contrast weights must be finite.');
effectiveX = X;
if isfield(SPM.xX,'xKXs') && isfield(SPM.xX.xKXs,'X')
    effectiveX = full(double(SPM.xX.xKXs.X));
end
assert(size(effectiveX,2)==size(X,2), 'Effective design dimensions disagree.');
projector = pinv(effectiveX)*effectiveX;
errors = sqrt(sum((C-projector*C).^2,1)) ./ max(sqrt(sum(C.^2,1)),eps);
nonzero = sqrt(sum(C.^2,1)) > tolerance;
reasons = strings(0,1);
if any(~nonzero), reasons(end+1)="One or more task contrasts are zero."; end
if any(errors>tolerance), reasons(end+1)="One or more task contrasts are not estimable in the fitted design."; end
df = NaN;
if isfield(SPM.xX,'erdf'), df=double(SPM.xX.erdf); end
if ~(isscalar(df) && isfinite(df) && df>0)
    reasons(end+1)="An estimated model with positive residual degrees of freedom is required.";
end
names = string(SPM.xX.name(:));
cellColumns = find(startsWith(lower(names),'grouptaskcell'));
subjectColumns = find(startsWith(lower(names),'subject'));
duplicated = false(numel(cellColumns),1);
for k=1:numel(cellColumns)
    if ~isempty(subjectColumns)
        duplicated(k)=any(max(abs(X(:,subjectColumns)-X(:,cellColumns(k))),[],1)<tolerance);
    end
end
if ~isempty(cellColumns) && numel(cellColumns)~=16
    reasons(end+1)=sprintf('GroupTaskCell has %d columns; the declared four-group/four-task design requires 16.',numel(cellColumns));
end
if any(duplicated)
    reasons(end+1)=sprintf('%d GroupTaskCell columns duplicate Subject columns.',sum(duplicated));
end
semanticError=nan(1,size(C,2)); semanticScale=semanticError;
semanticChecked=false;
if ~isempty(rowInfo)
    required={'ScanIndex','Group','Task'};
    assert(all(ismember(required,rowInfo.Properties.VariableNames)), 'row_info_csv requires ScanIndex, Group, Task.');
    assert(height(rowInfo)==size(X,1), 'Row manifest does not match the fitted design rows.');
    rowInfo=sortrows(rowInfo,'ScanIndex');
    assert(isequal(double(rowInfo.ScanIndex(:)),(1:size(X,1))'), 'ScanIndex must enumerate each fitted row exactly once.');
    tasks={'Safety','Vitality','Beauty','Imageability'};
    pairs=nchoosek(1:4,2);
    assert(size(C,2)==6, 'Semantic validation expects the six ordered task pairs.');
    group=string(rowInfo.Group); task=string(rowInfo.Task);
    assert(all(ismember(task,tasks)), 'Unexpected task names in the row manifest.');
    groups=unique(group,'stable');
    assert(numel(groups)==4, 'The declared Latin-square design requires four groups.');
    L=zeros(size(X,1),6);
    for j=1:6
        for g=1:numel(groups)
            a=group==groups(g) & task==tasks{pairs(j,1)};
            b=group==groups(g) & task==tasks{pairs(j,2)};
            assert(any(a)&&any(b), 'Every group requires observations for each task.');
            L(a,j)=1/(numel(groups)*sum(a));
            L(b,j)=-1/(numel(groups)*sum(b));
        end
    end
    expected=X'*L;
    for j=1:6
        if norm(expected(:,j))<=tolerance
            semanticError(j)=Inf;
        else
            semanticScale(j)=(expected(:,j)'*C(:,j))/(expected(:,j)'*expected(:,j));
            semanticError(j)=norm(C(:,j)-semanticScale(j)*expected(:,j))/max(norm(C(:,j)),eps);
        end
    end
    semanticChecked=true;
    if any(semanticError>tolerance) || any(semanticScale<=0) || any(~isfinite(semanticScale))
        reasons(end+1)="The six contrast weights do not represent the declared task directions/equal-group means in the fitted design.";
    end
end
omnibusRank=rank(C(:,1:min(3,size(C,2))),tolerance);
if size(C,2)==6 && omnibusRank~=3
    reasons(end+1)=sprintf('The omnibus task contrast rank is %d, not 3.',omnibusRank);
end
audit=struct('passed',isempty(reasons),'reasons',reasons,'n_observations',size(X,1), ...
    'n_parameters',size(X,2),'design_rank',rank(X),'effective_rank',rank(effectiveX), ...
    'residual_df',df,'omnibus_rank',omnibusRank,'group_task_columns',numel(cellColumns), ...
    'group_task_columns_duplicating_subject',sum(duplicated),'semantic_checked',semanticChecked, ...
    'tolerance',tolerance);
audit.contrasts=table(string(contrastNames(:)),nonzero(:),errors(:),semanticError(:),semanticScale(:), ...
    'VariableNames',{'Contrast','Nonzero','RelativeEstimabilityError','RelativeTaskSemanticError','ScaleRelativeToEqualGroupMean'});
end
