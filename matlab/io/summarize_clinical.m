function summarize_clinical(P, cfg)
%SUMMARIZE_CLINICAL  Print a summary of the patient table (patients with recordings only).

fprintf('\n=== Clinical data: %s ===\n', cfg.clinical_file);
fprintf('Patients with recordings: %d | included: %d | excluded: %d\n', ...
        height(P), sum(P.included), sum(~P.included));

E = P(~P.included, :);
if height(E) > 0
    fprintf('\nExcluded:\n');
    for i = 1:height(E)
        fprintf('  %s  (%d segm.)  %s\n', E.patient_id(i), E.n_segments(i), E.exclusion_reason(i));
    end
end

I = P(P.included, :);
fprintf('\nGroup (patients / segments / median age / men / women):\n');
for c = categories(I.diagnosis)'
    m = I.diagnosis == c{1};
    fprintf('  %-10s %3d / %3d / %.0f / %d / %d\n', c{1}, sum(m), sum(I.n_segments(m)), ...
            median(I.age(m), 'omitnan'), sum(m & I.sex == "M"), sum(m & I.sex == "F"));
end

% agreement with the expected counts (dataset-specific, see config_glos)
for c = fieldnames(cfg.expected_included)'
    got = sum(I.diagnosis == c{1});
    if got ~= cfg.expected_included.(c{1})
        warning('glos:classCount', '%s: %d (expected %d)', c{1}, got, ...
                cfg.expected_included.(c{1}));
    end
end

d = I.dysplasia_grade(I.diagnosis == "Dysplasia");
fprintf('\nDysplasia grade: LSIL %d, MSIL %d, HSIL %d, not graded %d\n\n', ...
        sum(d == "LSIL"), sum(d == "MSIL"), sum(d == "HSIL"), sum(isundefined(d)));
end
