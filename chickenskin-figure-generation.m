T = readtable('class_stress_strain.csv', 'TextType', 'string');

treatments = ["control", "elastase", "collagenase"];
labels = ["Control", "Elastase-treated", "Collagenase-treated"];

figure
hold on

selectedIDs = ["team11_control_2", "team15_elastase_1", "team21_collagenase_3"];
for k = 1:numel(treatments)
  specimen = T(T.SpecimenID == selectedIDs(k), :);

    plot(100 * specimen.LagrangianStrain, specimen.EngineeringStress_MPa, ...
        'LineWidth', 1.6, 'DisplayName', labels(k));

    fprintf('%s: %s\n', char(labels(k)), char(specimenIDs(k)));
end

xlabel('Lagrangian strain (%)', 'FontSize', 16)
ylabel('Engineering stress (MPa)', 'FontSize', 16)
legend('Location', 'best', 'FontSize', 12)
grid on
box on
exportgraphics(gcf, 'Chicken_Skin_Stress_Strain.png', 'Resolution', 300)
