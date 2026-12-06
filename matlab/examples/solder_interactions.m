function database = solder_interactions()
% SOLDER_INTERACTIONS Solder-alloy interactions read from the NIST solder TDB.
%   File: https://www.metallurgy.nist.gov/phase/solder/NIST-solder.tdb
%   Header: "Database for solder alloys under development. Compiled by
%   Ursula R. Kattner, NIST, Gaithersburg, MD, USA. Last update: 04-Aug-2017."
%   The file has Ag, Bi, Cu, Pb, Sb, and Sn. It has no indium, so In-Sn,
%   In-Ag, and In-Bi are not in this database.
%   An active line tagged 0 is not stored. Active fcc Ag-Sn lines tagged
%   99Din (A. T. Dinsdale, NPL, Fcc_a1 update, 1999) and active fcc Cu-Sn
%   lines tagged 99Lee (B.-J. Lee, KRISS, Fcc_a1 update, 1999) are internal
%   updates, not journal assessments. The commented journal lines they
%   replace are stored instead: fcc Ag-Sn from 96Oh and fcc Cu-Sn from 96Shi.
%   Other commented lines are earlier descriptions the file replaced with a
%   published active line, or a published line the file marked as readjusted
%   to an untagged value. Those are not stored. Hcp Pb-Sn is the second case:
%   the active line is tag 0 (+2000+17.1*T) and the commented 98Yoo line is
%   marked readjusted.
%   Cu-Pb liquid is tagged 95Bol. The reference list in this file does not
%   expand 95Bol, so that paper is not named here.
%   Tags that are stored:
%     86Hay  F.H. Hayes, H.L. Lukas, G. Effenberg and G. Petzow, Z. Metallkd. 77 (1986) 749-754; Ag-Cu, Ag-Pb, Ag-Cu-Pb
%     86Jon  B. Jonsson and J. Agren, Mater. Sci. Tech. 2 (1986) 913- 916; Sb-Sn (modified description)
%     89Fec  H.J. Fecht, M.-X. Zhang, Y.A. Chang and J.H. Perepezko, Metall. Trans. A 20A (1989) 795-803; Pb-Sn
%     90Tep  O. Teppo, J. Niemela and P. Taskinen, Thermochim. Acta 173 (1990) 137-150; Bi-Cu
%     94Kat  U.R. Kattner and W.J. Boettinger, J. Electron. Mater. 23 (1994) 603-610; Ag-Bi, Ag-Bi-Sn
%     95Bol  not expanded in the reference list of the file
%     96Lee  B.-J. Lee, C.-S. Oh and J.-H. Shim, J. Electron. Mater. 25 (1996) 983-991; Bi-Sn, In-Sn
%     96Oh  C.-S.Oh, J.-H. Shim, B.-J. Lee and D.N. Lee, J. Alloys Comp. 238 (1996) 155-166; Ag-Sb, Ag-Sn, Ag-Sb-Sn The liquidus shown in the paper does not agree with 86Jon that was used for Sb-Sn
%     96Shi  J.-H. Shim, C.-S.Oh, B.-J. Lee and D.N. Lee, Z. Metallkd. 87 (1996) 205-212; Cu-Sn
%     98Yoo  S.W. Yoon and H.M. Lee, CALPHAD 22 (1998) 167-178; Bi-Pb, Bi-Pb-Sn (L.st. changed from [89Din] to [91Din])
%
%   L lines print 298.15 K and a blank upper limit (,,). The upper limit stored is 3000 K, the limit printed on GHSERAG and GHSERSN in the same file.

    dm = calphad.data_model;
    elements = [
        dm.element_record('AG', 1.0787e+02, 5.7446e+03, 4.2551e+01, 'FCC_A1')
        dm.element_record('BI', 2.0898e+02, 6.4266e+03, 5.6735e+01, 'RHOMBO_A7')
        dm.element_record('CU', 6.3546e+01, 5.0041e+03, 3.3150e+01, 'FCC_A1')
        dm.element_record('PB', 2.0720e+02, 6.8785e+03, 6.4785e+01, 'FCC_A1')
        dm.element_record('SB', 1.2175e+02, 5.8702e+03, 4.5522e+01, 'RHOMBO_A7')
        dm.element_record('SN', 1.1869e+02, 6.3220e+03, 5.1195e+01, 'BCT_A5')
        ];
    species = [
        dm.species_record('AG', struct('AG', 1))
        dm.species_record('BI', struct('BI', 1))
        dm.species_record('CU', struct('CU', 1))
        dm.species_record('PB', struct('PB', 1))
        dm.species_record('SB', struct('SB', 1))
        dm.species_record('SN', struct('SN', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'AG', 'BI', 'CU', 'PB', 'SB', 'SN'})
        dm.phase_record('FCC_A1', [1, 1], {{'AG', 'BI', 'CU', 'PB', 'SB', 'SN'}, {'VA'}})
        dm.phase_record('BCC_A2', [1, 3], {{'CU', 'SN'}, {'VA'}})
        dm.phase_record('HCP_A3', [1, 0.5], {{'AG', 'BI', 'PB', 'SB', 'SN'}, {'VA'}})
        dm.phase_record('BCT_A5', 1, {'AG', 'BI', 'CU', 'PB', 'SB', 'SN'})
        dm.phase_record('RHOMBO_A7', 1, {'BI', 'PB', 'SB', 'SN'})
        dm.phase_record('DO3', [0.75, 0.25], {{'CU', 'SN'}, {'CU', 'SN'}})
        dm.phase_record('EPSILON', [0.75, 0.25], {{'AG', 'SB'}, {'AG', 'SB', 'SN'}})
        ];
    parameters = { ...
        % LIQUID
        Lpar('LIQUID', {'AG', 'BI'}, 0, [5953.61, 14.27487, -2.739828], '94Kat', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'BI'}, 1, [-4984.85, -1.35493], '94Kat', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'BI'}, 2, -1512.05, '94Kat', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'CU'}, 0, [17323.4, -4.46819], '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'CU'}, 1, [1654.38, -2.35285], '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'PB'}, 0, [6799.5, 44.94525, -6.3501], '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'PB'}, 1, [-2730.6, 1.25124], '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'PB'}, 2, [-1185.5, -0.16656], '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB'}, 0, [-821.8, -9.6561], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB'}, 1, [-19309, 4.4239], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB'}, 2, -10381.2, '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SN'}, 0, [-5146.7, -5.0103], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SN'}, 1, [-15799.3, 3.3208], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SN'}, 2, -6687.5, '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'BI', 'CU'}, 0, [23844.75, -9.84341], '90Tep', 298.15, 3000)
        Lpar('LIQUID', {'BI', 'CU'}, 1, [-1260.32, -1.19289], '90Tep', 298.15, 3000)
        Lpar('LIQUID', {'BI', 'PB'}, 0, [-4807.37, -1.25], '98Yoo', 298.15, 3000)
        Lpar('LIQUID', {'BI', 'SN'}, 0, [446.6, 0.87696], '96Lee', 298.15, 3000)
        Lpar('LIQUID', {'BI', 'SN'}, 1, [0, -1.2081], '96Lee', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'PB'}, 0, [27447, -4.798], '95Bol', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'PB'}, 1, [3253.1, -0.744], '95Bol', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'PB'}, 2, [4134, -3.302], '95Bol', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'SN'}, 0, [-9002.8, -5.8381], '96Shi', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'SN'}, 1, [-20100.4, 3.6366], '96Shi', 298.15, 3000)
        Lpar('LIQUID', {'CU', 'SN'}, 2, -10528.4, '96Shi', 298.15, 3000)
        Lpar('LIQUID', {'PB', 'SN'}, 0, [5368, 0.93414], '89Fec', 298.15, 3000)
        Lpar('LIQUID', {'PB', 'SN'}, 1, [97.8, 0.09354], '89Fec', 298.15, 3000)
        Lpar('LIQUID', {'SB', 'SN'}, 0, [-5695.14, -1.709], '86Jon', 298.15, 3000)
        Lpar('LIQUID', {'SB', 'SN'}, 1, 782.595, '86Jon', 298.15, 3000)
        Lpar('LIQUID', {'SB', 'SN'}, 2, 1840.91, '86Jon', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'CU', 'PB'}, 0, -21442.5, '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'CU', 'PB'}, 1, -20328.1, '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'CU', 'PB'}, 2, -27778.9, '86Hay', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB', 'SN'}, 0, [95275.5, -61.7966], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB', 'SN'}, 1, [-19022.1, 21.7912], '96Oh', 298.15, 3000)
        Lpar('LIQUID', {'AG', 'SB', 'SN'}, 2, [18150.3, -9.4021], '96Oh', 298.15, 3000)
        % FCC_A1
        Lpar('FCC_A1', {{'AG', 'BI'}, {'VA'}}, 0, [24927.08, -11.82749], '94Kat', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'CU'}, {'VA'}}, 0, [36061.88, -10.44288], '86Hay', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'CU'}, {'VA'}}, 1, -4310.12, '86Hay', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'PB'}, {'VA'}}, 0, [18993.7, 13.47519], '86Hay', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'PB'}, {'VA'}}, 1, [4226.8, -14.63006], '86Hay', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'SB'}, {'VA'}}, 0, [-22937.9, 54.18535], '96Oh', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'SB'}, {'VA'}}, 1, [-530.7, -58.38697], '96Oh', 298.15, 3000)
        Lpar('FCC_A1', {{'BI', 'CU'}, {'VA'}}, 0, 77868.73, '90Tep', 298.15, 3000)
        Lpar('FCC_A1', {{'BI', 'PB'}, {'VA'}}, 0, [-5208.18, 0.575], '98Yoo', 298.15, 3000)
        Lpar('FCC_A1', {{'PB', 'SN'}, {'VA'}}, 0, [4758.8, 2.4719], '89Fec', 298.15, 3000)
        Lpar('FCC_A1', {{'PB', 'SN'}, {'VA'}}, 1, [2293.4, -4.9197], '89Fec', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'SB', 'SN'}, {'VA'}}, 0, 75000, '96Oh', 298.15, 3000)
        Lpar('FCC_A1', {{'BI', 'PB', 'SN'}, {'VA'}}, 0, 10000, '98Yoo', 298.15, 3000)
        % BCC_A2
        Lpar('BCC_A2', {{'CU', 'SN'}, {'VA'}}, 0, [-44821.6, 51.2164], '96Shi', 298.15, 3000)
        Lpar('BCC_A2', {{'CU', 'SN'}, {'VA'}}, 1, [-6876.5, -56.4271], '96Shi', 298.15, 3000)
        % HCP_A3
        Lpar('HCP_A3', {{'AG', 'BI'}, {'VA'}}, 0, [24927.08, -11.82749], '94Kat', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'PB'}, {'VA'}}, 0, [18993.7, 13.4519], '86Hay', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'PB'}, {'VA'}}, 1, [4226.8, -14.63006], '86Hay', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'SB'}, {'VA'}}, 0, [-23050.3, 38.36772], '96Oh', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'SB'}, {'VA'}}, 1, [-5357.5, -45.06379], '96Oh', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'SN'}, {'VA'}}, 0, [1046.1, 10.23693], '96Oh', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'SN'}, {'VA'}}, 1, -40505.5, '96Oh', 298.15, 3000)
        Lpar('HCP_A3', {{'BI', 'PB'}, {'VA'}}, 0, [-7388.9, -0.68], '98Yoo', 298.15, 3000)
        Lpar('HCP_A3', {{'BI', 'PB'}, {'VA'}}, 1, [0, 2.86], '98Yoo', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'PB', 'SN'}, {'VA'}}, 0, 75000, '96Oh', 298.15, 3000)
        Lpar('HCP_A3', {{'AG', 'SB', 'SN'}, {'VA'}}, 0, 75000, '96Oh', 298.15, 3000)
        % BCT_A5
        Lpar('BCT_A5', {'AG', 'SB'}, 0, [0, 5], '96Oh', 298.15, 3000)
        Lpar('BCT_A5', {'AG', 'SN'}, 0, 18358.8, '96Oh', 298.15, 3000)
        Lpar('BCT_A5', {'BI', 'SN'}, 0, [-4828.9, -18.811], '96Lee', 298.15, 3000)
        Lpar('BCT_A5', {'BI', 'SN'}, 1, -8134.2, '96Lee', 298.15, 3000)
        Lpar('BCT_A5', {'PB', 'SN'}, 0, [19693.75, -15.89485], '89Fec', 298.15, 3000)
        Lpar('BCT_A5', {'SB', 'SN'}, 0, [25404.55, -36.2286], '86Jon', 298.15, 3000)
        Lpar('BCT_A5', {'SB', 'SN'}, 1, [-10404.55, 36.2286], '86Jon', 298.15, 3000)
        % RHOMBO_A7
        Lpar('RHOMBO_A7', {'BI', 'SN'}, 0, 18998, '98Yoo', 298.15, 3000)
        % DO3
        Lpar('DO3', {{'CU'}, {'CU', 'SN'}}, 0, [-1857.8, -2.5311], '96Shi', 298.15, 3000)
        Lpar('DO3', {{'CU'}, {'CU', 'SN'}}, 1, [0, -2.9894], '96Shi', 298.15, 3000)
        Lpar('DO3', {{'CU', 'SN'}, {'SN'}}, 0, [45850, -42.2191], '96Shi', 298.15, 3000)
        % EPSILON
        Lpar('EPSILON', {{'AG'}, {'AG', 'SB'}}, 0, -4873.3, '96Oh', 298.15, 3000)
        Lpar('EPSILON', {{'AG', 'SB'}, {'SB'}}, 0, 5932.3, '96Oh', 298.15, 3000)
        % FCC_A1
        Lpar('FCC_A1', {{'AG', 'SN'}, {'VA'}}, 0, [1445, 8.65984], '96Oh', 298.15, 3000)
        Lpar('FCC_A1', {{'AG', 'SN'}, {'VA'}}, 1, -36541.5, '96Oh', 298.15, 3000)
        Lpar('FCC_A1', {{'CU', 'SN'}, {'VA'}}, 0, [-10672, -1.4837], '96Shi', 298.15, 3000)
        Lpar('FCC_A1', {{'CU', 'SN'}, {'VA'}}, 1, [-15331.3, 6.9539], '96Shi', 298.15, 3000)
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, T_low, T_high);
end
