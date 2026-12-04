function P = load_clinical(cfg)
%LOAD_CLINICAL  Read input_data/clinical.csv into a patient table.
%
%   clinical.csv - one row per patient:
%     patient_id        "P07"
%     diagnosis         Benign / Dysplasia / Cancer; empty = patient excluded
%     exclusion_reason  why the patient was excluded (empty if included)
%     age               years
%     sex               M / F
%     dysplasia_grade   LSIL / MSIL / HSIL (dysplasia only; may be empty)
%
%   Output columns: patient_num, patient_id, included, exclusion_reason, diagnosis
%   (categorical), age, sex (categorical), dysplasia_grade (ordinal).

f = cfg.clinical_file;
if ~isfile(f)
    error('glos:noClinical', 'Clinical data file not found: %s', f);
end
txtcols = {'patient_id', 'diagnosis', 'exclusion_reason', 'sex', 'dysplasia_grade'};
opts = detectImportOptions(f, 'Delimiter', ',', 'TextType', 'string');
opts = setvartype(opts, txtcols, 'string');
opts = setvartype(opts, 'age', 'double');
C = readtable(f, opts);
for c = txtcols
    v = strtrim(C.(c{1}));
    v(ismissing(v)) = "";
    C.(c{1}) = v;
end

tok = regexp(cellstr(C.patient_id), '^P(\d+)$', 'tokens', 'once');
if any(cellfun(@isempty, tok))
    error('glos:badId', 'patient_id must look like "P07".');
end
patient_num = cellfun(@(t) str2double(t{1}), tok);
patient_num = patient_num(:);
if numel(unique(patient_num)) ~= height(C)
    error('glos:dupId', 'Duplicated patient_id in %s', f);
end

GROUPS = ["Benign", "Dysplasia", "Cancer"];
bad = C.diagnosis ~= "" & ~ismember(C.diagnosis, GROUPS);
if any(bad)
    error('glos:badDx', 'Unknown diagnosis: %s', strjoin(unique(C.diagnosis(bad)), ', '));
end
bad = ~ismember(C.sex, ["M", "F"]) & C.diagnosis ~= "";
if any(bad)
    error('glos:badSex', 'sex must be M or F (patients: %s)', strjoin(C.patient_id(bad), ', '));
end

included         = C.diagnosis ~= "";
patient_id       = C.patient_id;
exclusion_reason = C.exclusion_reason;
diagnosis        = categorical(C.diagnosis, GROUPS);       % "" -> <undefined>
age              = C.age;
sex              = categorical(C.sex, ["M", "F"]);
g = upper(C.dysplasia_grade);  g(~ismember(g, ["LSIL", "MSIL", "HSIL"])) = missing;
dysplasia_grade  = categorical(g, ["LSIL", "MSIL", "HSIL"], 'Ordinal', true);

P = table(patient_num, patient_id, included, exclusion_reason, diagnosis, age, sex, dysplasia_grade);
P = sortrows(P, 'patient_num');
end
