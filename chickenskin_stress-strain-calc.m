workbook = "IDEAS Module 5 tensile test sample data (F'26).xlsx";
sheet = readcell(workbook, 'Sheet', 'Sheet1', 'Range', 'A1:W37');
files = dir(fullfile('raw_csv', '**', '*.csv'));
fileNames = lower(string({files.name}));

factor = 10;
curves = {};
logRows = {};

for row = 2:4:34
    label = split(lower(strtrim(string(sheet{row, 1}))));
    treatment = label(1);
    replicate = str2double(label(2));

    for team = 1:21
        col = team + 2;
        outcome = strtrim(string(sheet{row, col}));

        if ismissing(outcome) || ~strcmpi(outcome, "Worked")
            continue
        end

        id = string(sprintf('team%02d_%s_%d', team, ...
            char(treatment), replicate));

        matches = find(startsWith(fileNames, id + "_") | ...
            fileNames == id + ".csv");

        if isempty(matches)
            logRows(end+1, :) = {id, "Missing CSV"};
            continue
        elseif numel(matches) > 1
            logRows(end+1, :) = {id, "Multiple matching CSVs"};
            continue
        end

        dims = str2double(string(sheet(row+1:row+3, col)));
        if any(~isfinite(dims) | dims <= 0)
            logRows(end+1, :) = {id, "Check dimensions in spreadsheet"};
            continue
        end

        path = fullfile(files(matches).folder, files(matches).name);
        try
            headers = readcell(path, 'Range', 'A1:C2');
            names = lower(strtrim(string(headers(1, :))));
            units = lower(strtrim(string(headers(2, :))));
            if ~isequal(names, ["time", "displacement", "force"]) || ...
                    ~isequal(erase(erase(units, "("), ")"), ["s", "mm", "n"])
                error('Check CSV column names or units.')
            end

            data = readmatrix(path, 'NumHeaderLines', 2);
            data = data(all(isfinite(data(:, 1:3)), 2), :);
            if size(data, 1) < 30
                error('Too few numeric data rows.')
            end

            displacement = data(:, 2);
            force = data(:, 3);
            [~, peakIndex] = max(force);

            if displacement(peakIndex) <= displacement(1)
                error('Check displacement direction during loading.')
            end

            displacement = decimate(displacement - displacement(1), factor);
            displacement = displacement - displacement(1);
            force = decimate(force, factor);

            width0 = dims(1);
            thickness0 = dims(2);
            L0 = dims(3);

            strain = ((1 + displacement / L0).^2 - 1) / 2;
            stress = force / (width0 * thickness0);

            n = numel(strain);
            curves{end+1, 1} = table(repmat(id, n, 1), ...
                repmat(treatment, n, 1), strain, stress, ...
                'VariableNames', {'SpecimenID', 'Treatment', ...
                'LagrangianStrain', 'EngineeringStress_MPa'});

            logRows(end+1, :) = {id, "Processed"};
        catch err
            logRows(end+1, :) = {id, string(err.message)};
        end
    end
end

batchLog = cell2table(logRows, 'VariableNames', {'SpecimenID', 'Status'});
writetable(batchLog, 'batch_log.csv');

if ~isempty(curves)
    combined = vertcat(curves{:});
    writetable(combined, 'class_stress_strain.csv');
end

fprintf('Processed %d of %d tests marked Worked.\n', ...
    numel(curves), height(batchLog));
