function database = cu_sn_zn_interactions()
%CU_SN_ZN_INTERACTIONS Cu-Sn-Zn ternary interactions read from an open thesis.
%   Caterina Radogna, "Thermodynamic modelling of the copper-zinc-tin
%   ternary system," Degree Project, KTH, Stockholm, 2023:
%   https://www.diva-portal.org/smash/get/diva2:1774658/FULLTEXT01.pdf
%   Table 2.2, "Optimized terms for the excess Gibbs energy [26]", reprints
%   the liquid and bcc ternary parameters and attributes them to
%   T. Jantzen and P. J. Spencer, "Thermodynamic assessments of the Cu-Pb-Zn
%   and Cu-Sn-Zn systems," Tech. Rep. 3, 1998, pp. 417-434. That report was
%   not opened. Table 4.2 gives the fcc and bcc order-0 parameters optimized
%   in the thesis. Constituent order is Cu, Sn, Zn, the order printed in
%   both tables. Muggianu order 0 multiplies Cu, order 1 multiplies Sn, and
%   order 2 multiplies Zn.
%
%   Liquid, from Table 2.2:
%     0L = 2002
%     1L = 0
%     2L = 39275 + 30.239 T
%   Bcc, order 0 from Table 4.2, orders 1 and 2 from Table 2.2:
%     0L = 89827.127 - 135.07 T
%     1L = 502113
%     2L = 100 T
%   Table 2.2 also prints bcc 0L = -30591.72 - 127.41 T. Table 4.2 replaces
%   that value, so the earlier number is not stored.
%   Fcc, from Table 4.2:
%     0L = -105772.845 + 122.78 T
%
%   Neither table prints a temperature interval. The polynomials are stored
%   from 298.15 K to 6000 K so each record has piece limits. That interval
%   is not an assessed limit from the thesis.
%
%   Not in these tables, and not stored here:
%   - Miettinen's Cu-Sn-Zn parameters. The thesis discusses them and does
%     not print the coefficients.
%   - Binary Cu-Zn and Sn-Zn interactions.
%   - Binary Cu-Sn interactions. A different published Cu-Sn set is in
%     solder_interactions, from the NIST solder file.
%   Cu and Sn element records are the ELEMENT lines of
%   https://www.metallurgy.nist.gov/phase/solder/NIST-solder.tdb
%   The Zn record is the ELEMENT line of the NIMS Al-Zn file cited by
%   al_zn_interactions. That line names the reference state HCP_ZN.

    dm = calphad.data_model;
    elements = [
        dm.element_record('CU', 6.3546e+01, 5.0041e+03, 3.3150e+01, 'FCC_A1')
        dm.element_record('SN', 1.1869e+02, 6.3220e+03, 5.1195e+01, 'BCT_A5')
        dm.element_record('ZN', 6.5390e+01, 5.6568e+03, 4.1631e+01, 'HCP_ZN')
        ];
    species = [
        dm.species_record('CU', struct('CU', 1))
        dm.species_record('SN', struct('SN', 1))
        dm.species_record('ZN', struct('ZN', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'CU', 'SN', 'ZN'})
        dm.phase_record('FCC_A1', [1, 1], {{'CU', 'SN', 'ZN'}, {'VA'}})
        dm.phase_record('BCC_A2', [1, 3], {{'CU', 'SN', 'ZN'}, {'VA'}})
        dm.phase_record('BCT_A5', 1, {'SN'})
        dm.phase_record('HCP_ZN', 1, {'ZN'})
        ];
    parameters = { ...
        Lpar('LIQUID', {'CU', 'SN', 'ZN'}, 0, 2002, 'Jantzen1998', 298.15, 6000)
        Lpar('LIQUID', {'CU', 'SN', 'ZN'}, 1, 0, 'Jantzen1998', 298.15, 6000)
        Lpar('LIQUID', {'CU', 'SN', 'ZN'}, 2, [39275, 30.239], 'Jantzen1998', 298.15, 6000)
        Lpar('BCC_A2', {{'CU', 'SN', 'ZN'}, {'VA'}}, 0, [89827.127, -135.07], 'Radogna2023', 298.15, 6000)
        Lpar('BCC_A2', {{'CU', 'SN', 'ZN'}, {'VA'}}, 1, 502113, 'Jantzen1998', 298.15, 6000)
        Lpar('BCC_A2', {{'CU', 'SN', 'ZN'}, {'VA'}}, 2, [0, 100], 'Jantzen1998', 298.15, 6000)
        Lpar('FCC_A1', {{'CU', 'SN', 'ZN'}, {'VA'}}, 0, [-105772.845, 122.78], 'Radogna2023', 298.15, 6000)
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref, T_low, T_high)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, T_low, T_high);
end
