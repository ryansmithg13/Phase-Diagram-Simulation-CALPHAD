function database = ti_al_v_interactions()
% TI_AL_V_INTERACTIONS Ti-Al-V interactions read from an open supplementary TDB.
%   The file is the thermodynamic database attached to G. Lindwall et al.,
%   Journal of Phase Equilibria and Diffusion 39 (2018) 731-746,
%   DOI 10.1007/s11669-018-0673-9:
%   https://static-content.springer.com/esm/art%3A10.1007%2Fs11669-018-0673-9/MediaObjects/11669_2018_673_MOESM1_ESM.tdb
%   The file header says "Database file, Thermodynamics of the Ti-Al-V system,
%   2018-05-02. Database by G. Lindwall et al., NIST/KTH." Every parameter
%   is tagged REF0. LIST_OF_REFERENCES in that file has no source text, so a
%   line is not assigned here to an earlier paper.
%   TDB PARAMETER G lines with two or three constituents on one sublattice are
%   stored as L parameters. Constituent order is the printed order. A constant
%   function printed in the same file (VV51 and the other VV symbols, UN_ASS,
%   and ZERO) is substituted before the polynomial is stored.
%   UN_ASS is +0.0 from 298.15 K to 300 K. ZERO is +0.0 from 298.15 K to 3000 K.
%   Parameter lines that use those symbols print 298.15 K to 6000 K, and that
%   printed interval is stored with the value 0.
%   Lines that begin with $ are not stored. That includes the commented BCC_B2
%   block. End-member G lines that add GHSER lattice stabilities are not
%   interaction coefficients and are not stored.
%   A parameter with two mixing sublattices, or with more than three
%   constituents on one sublattice, is stored but calphad.mixing.excess_G
%   rejects that phase.
%
%   Piece limits are the numbers printed on each PARAMETER line.

    dm = calphad.data_model;
    elements = [
        dm.element_record('AL', 2.6982e+01, 4.5773e+03, 2.8322e+01, 'FCC_A1')
        dm.element_record('TI', 4.7880e+01, 4.8100e+03, 3.0648e+01, 'HCP_A3')
        dm.element_record('V', 5.0941e+01, 4.5070e+03, 3.0890e+01, 'BCC_A2')
        ];
    species = [
        dm.species_record('AL', struct('AL', 1))
        dm.species_record('TI', struct('TI', 1))
        dm.species_record('V', struct('V', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'AL', 'TI', 'V'})
        dm.phase_record('AL2TI', [2, 1], {{'AL', 'TI'}, {'AL', 'TI', 'V'}})
        dm.phase_record('AL3M', [3, 1], {{'AL', 'TI', 'V'}, {'AL', 'TI', 'V'}})
        dm.phase_record('AL3TI_L', [3, 1], {{'AL', 'TI'}, {'AL', 'TI'}})
        dm.phase_record('AL5TI2', [5, 2], {{'AL', 'TI'}, {'AL', 'TI'}})
        dm.phase_record('AL8V5', [6, 2, 3, 2], {{'AL'}, {'AL', 'TI', 'V'}, {'AL', 'TI', 'V'}, {'V'}})
        dm.phase_record('ALTI', [1, 1, 2], {{'AL', 'TI', 'V'}, {'AL', 'TI', 'V'}, {'VA'}})
        dm.phase_record('ALTI3_D019', [3, 1, 2], {{'AL', 'TI', 'V'}, {'AL', 'TI'}, {'VA'}})
        dm.phase_record('BCC_A2', [1, 3], {{'AL', 'TI', 'V'}, {'VA'}})
        dm.phase_record('FCC_A1', [1, 1], {{'AL', 'TI', 'V'}, {'VA'}})
        dm.phase_record('HCP_A3', [1, 0.5], {{'AL', 'TI', 'V'}, {'VA'}})
        ];
    parameters = { ...
        % LIQUID
        Lpar('LIQUID', {'AL', 'TI'}, 0, [-118048, 41.972], 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'TI'}, 1, [-23613, 19.704], 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'TI'}, 2, [34757, -13.844], 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'TI', 'V'}, 0, -120000, 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'TI', 'V'}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'TI', 'V'}, 2, 300000, 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'V'}, 0, [-78539.7392, 10.0693642], 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'AL', 'V'}, 1, 17593.7037, 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'TI', 'V'}, 0, -487.022551, 'REF0', 298.15, 6000)
        Lpar('LIQUID', {'TI', 'V'}, 1, 2730.75528, 'REF0', 298.15, 6000)
        % AL2TI
        Lpar('AL2TI', {{'AL', 'TI'}, {'AL'}}, 0, [-50997, 14.098], 'REF0', 298.15, 6000)
        Lpar('AL2TI', {{'AL'}, {'AL', 'TI'}}, 0, [-50997, 14.098], 'REF0', 298.15, 6000)
        Lpar('AL2TI', {{'TI'}, {'AL', 'TI'}}, 0, [-65359, 12.733], 'REF0', 298.15, 6000)
        Lpar('AL2TI', {{'AL', 'TI'}, {'TI'}}, 0, [-65359, 12.733], 'REF0', 298.15, 6000)
        % AL3M
        Lpar('AL3M', {{'AL', 'TI'}, {'AL'}}, 0, -67583, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL', 'V'}, {'AL'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL'}, {'AL', 'TI'}}, 0, -67583, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL'}, {'AL', 'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'TI'}, {'AL', 'TI'}}, 0, -93086, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'V'}, {'AL', 'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL', 'TI'}, {'TI'}}, 0, -93086, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL'}, {'TI', 'V'}}, 0, [-102713, 60], 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'TI', 'V'}, {'TI'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'TI'}, {'TI', 'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'V'}, {'TI', 'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'AL', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL3M', {{'TI', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        % AL3TI_L
        Lpar('AL3TI_L', {{'AL', 'TI'}, {'AL'}}, 0, [-79752, 26.614], 'REF0', 298.15, 6000)
        Lpar('AL3TI_L', {{'AL'}, {'AL', 'TI'}}, 0, [-79752, 26.614], 'REF0', 298.15, 6000)
        Lpar('AL3TI_L', {{'TI'}, {'AL', 'TI'}}, 0, -118520, 'REF0', 298.15, 6000)
        Lpar('AL3TI_L', {{'AL', 'TI'}, {'TI'}}, 0, -118520, 'REF0', 298.15, 6000)
        % AL5TI2
        Lpar('AL5TI2', {{'AL', 'TI'}, {'AL'}}, 0, -108171, 'REF0', 298.15, 6000)
        Lpar('AL5TI2', {{'AL'}, {'AL', 'TI'}}, 0, -108171, 'REF0', 298.15, 6000)
        Lpar('AL5TI2', {{'TI'}, {'AL', 'TI'}}, 0, [-232241, 10.101], 'REF0', 298.15, 6000)
        Lpar('AL5TI2', {{'AL', 'TI'}, {'TI'}}, 0, [-232241, 10.101], 'REF0', 298.15, 6000)
        % AL8V5
        Lpar('AL8V5', {{'AL'}, {'AL', 'V'}, {'AL'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL', 'TI'}, {'AL'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL'}, {'AL', 'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL'}, {'AL', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'TI'}, {'AL', 'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'TI'}, {'AL', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'V'}, {'AL', 'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'V'}, {'AL', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL', 'TI'}, {'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL', 'V'}, {'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL'}, {'TI', 'V'}, {'V'}}, 0, -159100.79, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'TI', 'V'}, {'TI'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'TI'}, {'TI', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'V'}, {'TI', 'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL', 'TI'}, {'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'AL', 'V'}, {'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('AL8V5', {{'AL'}, {'TI', 'V'}, {'V'}, {'V'}}, 0, 0, 'REF0', 298.15, 6000)
        % ALTI
        Lpar('ALTI', {{'AL', 'TI'}, {'AL'}, {'VA'}}, 0, [-88993, 41.695], 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL', 'TI'}, {'AL'}, {'VA'}}, 1, 27363, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL', 'TI'}, {'AL'}, {'VA'}}, 2, 42189, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'TI'}, {'VA'}}, 0, [-88993, 41.695], 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'TI'}, {'VA'}}, 1, 27363, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'TI'}, {'VA'}}, 2, 42189, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'TI', 'V'}, {'VA'}}, 0, -110836.3, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'V'}, {'VA'}}, 0, -25000, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'V'}, {'VA'}}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'AL', 'V'}, {'VA'}}, 2, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'TI'}, {'AL', 'TI'}, {'VA'}}, 0, [-31963, 6.952], 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'V'}, {'AL', 'TI'}, {'VA'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'V'}, {'AL', 'TI'}, {'VA'}}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'V'}, {'AL', 'TI'}, {'VA'}}, 2, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL', 'TI'}, {'TI'}, {'VA'}}, 0, [-31963, 6.952], 'REF0', 298.15, 6000)
        Lpar('ALTI', {{'AL'}, {'TI', 'V'}, {'VA'}}, 0, [-15329.265, 0.83886747], 'REF0', 298.15, 6000)
        % ALTI3_D019
        Lpar('ALTI3_D019', {{'AL', 'TI'}, {'AL'}, {'VA'}}, 0, [-269912, 86.338], 'REF0', 298.15, 6000)
        Lpar('ALTI3_D019', {{'AL', 'TI', 'V'}, {'AL'}, {'VA'}}, 0, -118612.53, 'REF0', 298.15, 6000)
        Lpar('ALTI3_D019', {{'AL', 'V'}, {'AL'}, {'VA'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('ALTI3_D019', {{'TI', 'V'}, {'AL'}, {'VA'}}, 0, -3764.2103, 'REF0', 298.15, 6000)
        Lpar('ALTI3_D019', {{'TI'}, {'AL', 'TI'}, {'VA'}}, 0, [-13704, 5.318], 'REF0', 298.15, 6000)
        % BCC_A2
        Lpar('BCC_A2', {{'AL', 'TI'}, {'VA'}}, 0, [-132903, 39.961], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'TI'}, {'VA'}}, 1, 4890, 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'TI'}, {'VA'}}, 2, 400, 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'TI', 'V'}, {'VA'}}, 0, [250.05377, -2.1252566], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'TI', 'V'}, {'VA'}}, 1, [-21246.467, 13.595143], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'TI', 'V'}, {'VA'}}, 2, [-117849.59, 109.48313], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'V'}, {'VA'}}, 0, [-79105.7344, 0.654036617], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'AL', 'V'}, {'VA'}}, 1, 6644.63293, 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'TI', 'V'}, {'VA'}}, 0, [9782.97194, -2.1414765], 'REF0', 298.15, 6000)
        Lpar('BCC_A2', {{'TI', 'V'}, {'VA'}}, 1, 827.027631, 'REF0', 298.15, 6000)
        % FCC_A1
        Lpar('FCC_A1', {{'AL', 'TI'}, {'VA'}}, 0, [-119185, 40.723], 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'TI', 'V'}, {'VA'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'TI', 'V'}, {'VA'}}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'TI', 'V'}, {'VA'}}, 2, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'V'}, {'VA'}}, 0, -64732.3214, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'AL', 'V'}, {'VA'}}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'TI', 'V'}, {'VA'}}, 0, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'TI', 'V'}, {'VA'}}, 1, 0, 'REF0', 298.15, 6000)
        Lpar('FCC_A1', {{'TI', 'V'}, {'VA'}}, 2, 0, 'REF0', 298.15, 6000)
        % HCP_A3
        Lpar('HCP_A3', {{'AL', 'TI'}, {'VA'}}, 0, [-134164, 37.863], 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'TI'}, {'VA'}}, 1, [-3475, 0.825], 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'TI'}, {'VA'}}, 2, -7756, 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'TI', 'V'}, {'VA'}}, 0, 12000, 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'TI', 'V'}, {'VA'}}, 1, [-23015.857, 0.39410687], 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'TI', 'V'}, {'VA'}}, 2, 0, 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'V'}, {'VA'}}, 0, [-95000, 20], 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'AL', 'V'}, {'VA'}}, 1, -6000, 'REF0', 298.15, 6000)
        Lpar('HCP_A3', {{'TI', 'V'}, {'VA'}}, 0, [16628.1753, -4.24169713], 'REF0', 298.15, 6000)
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, T_low, T_high);
end
