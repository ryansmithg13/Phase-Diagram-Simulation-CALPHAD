function database = fe_cr_ni_interactions()
%FE_CR_NI_INTERACTIONS Iron-chromium-nickel interactions read from an open TDB.
%   The numbers are the Gibbs interaction parameters in the Cr-Fe-Ni TDB
%   written by T. Abe, K. Hashimoto, and Y. Sawada, National Institute for
%   Materials Science, 11 May 2012 (Copyright (C) NIMS 2012), as published
%   in the open pycalphad sandbox copy:
%   https://raw.githubusercontent.com/richardotis/pycalphad-sandbox/master/crfeni_mie.tdb
%   Each PARAMETER line below is transcribed from that file, including the
%   300 K to 6000 K limits printed on the line. The file's own header
%   attributes the set to the papers cited on each parameter. Those journal
%   articles were not retrieved as open text; the coefficients were read
%   from this TDB.
%
%   The TDB stores interactions as PARAMETER G(...;degree). They are L
%   parameters here: degree is the Redlich-Kister power for a pair and the
%   Muggianu index for a triplet. Constituent order is the printed order.
%   For ternary order v, the weight is the Muggianu-corrected site fraction
%   of the (v+1)th constituent. On the simplex that weight is the site
%   fraction itself, so order 0 multiplies y_CR, order 1 multiplies y_FE,
%   and order 2 multiplies y_NI.
%
%   Liquid (CR,FE,NI), 300 K to 6000 K:
%     L(CR,FE;0) = -17737 + 7.996546 T          B.-J. Lee, Calphad 17 (1993) 251-268
%     L(CR,FE;1) = -1331                         DOI 10.1016/0364-5916(93)90004-u
%     L(CR,NI;0) = 318 - 7.3318 T                B.-J. Lee, Calphad 16 (1992) 121-149
%     L(CR,NI;1) = 16941 - 6.3696 T              DOI 10.1016/0364-5916(92)90002-f
%     L(FE,NI;0) = -16911 + 5.1622 T             Lee (1993), as above
%     L(FE,NI;1) = 10180 - 4.146656 T
%     L(CR,FE,NI;0) = 130000 - 50 T              J. Miettinen, Calphad 23 (1999) 231-248
%     L(CR,FE,NI;1) = 80000 - 50 T               DOI 10.1016/s0364-5916(99)00027-9
%     L(CR,FE,NI;2) = 60000 - 50 T
%   Bcc (CR,FE,NI)1(VA)3:
%     L(CR,FE:VA;0) = 20500 - 9.68 T             J.-O. Andersson and B. Sundman,
%                                                Calphad 11 (1987) 83-92
%                                                DOI 10.1016/0364-5916(87)90021-6
%     L(CR,NI:VA;0) = 17170 - 11.8199 T          Lee (1992)
%     L(CR,NI:VA;1) = 34418 - 11.8577 T
%     L(CR,FE,NI:VA;0) = 6000 + 10 T             Miettinen (1999)
%     L(CR,FE,NI:VA;1) = -18500 + 10 T
%     L(CR,FE,NI:VA;2) = -27000 + 10 T
%   Fcc (CR,FE,NI)1(VA)1:
%     L(CR,FE:VA;0) = 10833 - 7.477 T            Andersson and Sundman (1987)
%     L(CR,FE:VA;1) = 1410
%     L(CR,NI:VA;0) = 8030 - 12.8801 T           Lee (1992)
%     L(CR,NI:VA;1) = 33080 - 16.0362 T
%     L(CR,FE,NI:VA;0) = 10000 + 10 T            Miettinen (1999)
%     L(CR,FE,NI:VA;1) = -6500
%     L(CR,FE,NI:VA;2) = 48000
%   Hcp (CR,FE,NI)1(VA)0.5, only the pair present in the file:
%     L(CR,FE:VA;0) = 10833 - 7.477 T            Lee (1992)
%
%   Sigma is the three-sublattice phase (FE,NI)8(CR)4(CR,FE,NI)18. The
%   numbers stored here are only the numeric formation terms printed in
%   the TDB. They do not include the unary lattice-stability sums that the
%   TDB adds on the same lines (8*GFCC + 4*GBCC + 18*GBCC).
%     G(FE:CR:CR) = 92300 - 95.96 T     tag 1987And
%     G(FE:CR:FE) = 117300 - 95.96 T    tag 1987And
%     G(NI:CR:CR) = 180000 - 170 T      tag 1999Mie
%   The same two Fe-Cr numbers are printed by L. Dreval, M. Turchanin,
%   A. Abdulov, and A. Bondar, Chem. Met. Alloys 3 (2010) 132-139, Table 2,
%   whose prose attributes the Fe-Cr coefficients to Andersson and Sundman
%   (1987). The table's subscripts were not readable as distinct Fe:Cr:Fe
%   versus Fe:Cr:Cr labels; the assignment above is the NIMS constituent
%   order, which matches 22 Cr versus 4 Cr + 18 Fe in the unary sums.
%
%   BCC magnetic parameters, p = 0.4 and antiferromagnetic factor -1:
%     TC(FE:VA) = 1043, BMAGN(FE:VA) = 2.22
%       Read from the Goehring et al. supplementary TDB, tag 79Agr
%       (J. Agren, Metall. Trans. A 10A (1979) 1847-1852). The NIMS file
%       prints the same two constants with no paper tag on the line.
%     TC(CR,FE:VA;0) = 1650, TC(CR,FE:VA;1) = 550, BMAGN(CR,FE:VA;0) = -0.85
%       tag 1987And, and the same three numbers in Dreval Table 2.
%   A Cr-Fe magnetic sum from this file is the Cr and Fe end-members
%   plus that interaction. Nickel's end-member is not included.
%   BCC chromium, from A. T. Dinsdale, Calphad 15 (1991) 317-425,
%   the Cr page "Data for Cr in the form of G-HSER", which prints
%   TN = 311.5 and beta = 0.008 for BCC_A2. The same pair is repeated
%   under "Data for Cr relative to paramagnetic BCC_A2". Dinsdale's p for
%   BCC_A2 is 0.40. Stored as TC = -311.5 so the BCC antiferromagnetic
%   factor -1 recovers that Neel temperature, and BMAGN = 0.008 as printed.
%
%   Omitted on purpose:
%   - Bcc and fcc Fe-Ni interactions. The TDB attributes them to
%     unpublished work: Z. S. Xing, D. D. Gohil, A. T. Dinsdale, and
%     T. Chart, NPL DMA(A) 103, London, 1985. No other open published
%     Fe-Ni solid-solution assessment was read, so those numbers are not
%     entered. A ternary bcc or fcc energy from this database therefore
%     does not include the Fe-Ni pair. The Cr-Fe edge (x_NI = 0) does not
%     need it.
%   - Sigma end-members that are not a readable numeric excess.
%     G(FE:CR:NI) and G(NI:CR:FE) are written in the NIMS file as pure
%     lattice-stability sums tagged 1990Hil. M. Hillert and C. Qiu,
%     Metall. Trans. A 21A (1990) 1673-1680, and the update in
%     Metall. Trans. A 22A (1991) 2187-2198, were not obtained, so no
%     Hillert coefficient (including a zero excess) is stored.
%     G(NI:CR:NI) = 175400 is tagged to P. Gustafson, internal report
%     No. 74, KTH, March 1987, which was not available.
%   - BCC nickel TC and beta. The nickel pages of Dinsdale, Calphad 15
%     (1991) 317-425, were not in the text that could be read. The untagged
%     NIMS lines TC(NI:VA) = 575 and BMAGN(NI:VA) = 0.85 are not used
%     in their place.
%   - TC(CR,NI:VA) and BMAGN(CR,NI:VA), tagged to unpublished Chart work,
%     and TC(FE,NI:VA) and BMAGN(FE,NI:VA), tagged 1985Xing.
%   - Unary lattice-stability functions (GLIQCR, GBCCFE, GFCCNI, and the
%     rest). They are not interaction coefficients.
%   - Hcp Cr-Ni, Fe-Ni, and Cr-Fe-Ni interactions: the TDB has none.

    dm = calphad.data_model;
    elements = [
        dm.element_record('CR', 51.996, 4050, 23.560, 'BCC_A2')
        dm.element_record('FE', 55.847, 4489, 27.28, 'BCC_A2')
        dm.element_record('NI', 58.69, 4787, 29.7955, 'FCC_A1')
        ];
    species = [
        dm.species_record('CR', struct('CR', 1))
        dm.species_record('FE', struct('FE', 1))
        dm.species_record('NI', struct('NI', 1))
        dm.species_record('VA')
        ];
    phases = [
        dm.phase_record('LIQUID', 1, {'CR', 'FE', 'NI'})
        dm.phase_record('BCC_A2', [1, 3], {{'CR', 'FE', 'NI'}, {'VA'}})
        dm.phase_record('FCC_A1', [1, 1], {{'CR', 'FE', 'NI'}, {'VA'}})
        dm.phase_record('HCP_A3', [1, 0.5], {{'CR', 'FE', 'NI'}, {'VA'}})
        dm.phase_record('SIGMA', [8, 4, 18], {{'FE', 'NI'}, {'CR'}, {'CR', 'FE', 'NI'}})
        ];
    parameters = { ...
        Lpar('LIQUID', {'CR', 'FE'}, 0, [-17737, 7.996546], '1993Lee')
        Lpar('LIQUID', {'CR', 'FE'}, 1, -1331, '1993Lee')
        Lpar('LIQUID', {'CR', 'NI'}, 0, [318, -7.3318], '1992Lee')
        Lpar('LIQUID', {'CR', 'NI'}, 1, [16941, -6.3696], '1992Lee')
        Lpar('LIQUID', {'FE', 'NI'}, 0, [-16911, 5.1622], '1993Lee')
        Lpar('LIQUID', {'FE', 'NI'}, 1, [10180, -4.146656], '1993Lee')
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 0, [130000, -50], '1999Mie')
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 1, [80000, -50], '1999Mie')
        Lpar('LIQUID', {'CR', 'FE', 'NI'}, 2, [60000, -50], '1999Mie')
        Lpar('BCC_A2', {{'CR', 'FE'}, {'VA'}}, 0, [20500, -9.68], '1987And')
        Lpar('BCC_A2', {{'CR', 'NI'}, {'VA'}}, 0, [17170, -11.8199], '1992Lee')
        Lpar('BCC_A2', {{'CR', 'NI'}, {'VA'}}, 1, [34418, -11.8577], '1992Lee')
        Lpar('BCC_A2', {{'CR', 'FE', 'NI'}, {'VA'}}, 0, [6000, 10], '1999Mie')
        Lpar('BCC_A2', {{'CR', 'FE', 'NI'}, {'VA'}}, 1, [-18500, 10], '1999Mie')
        Lpar('BCC_A2', {{'CR', 'FE', 'NI'}, {'VA'}}, 2, [-27000, 10], '1999Mie')
        Lpar('FCC_A1', {{'CR', 'FE'}, {'VA'}}, 0, [10833, -7.477], '1987And')
        Lpar('FCC_A1', {{'CR', 'FE'}, {'VA'}}, 1, 1410, '1987And')
        Lpar('FCC_A1', {{'CR', 'NI'}, {'VA'}}, 0, [8030, -12.8801], '1992Lee')
        Lpar('FCC_A1', {{'CR', 'NI'}, {'VA'}}, 1, [33080, -16.0362], '1992Lee')
        Lpar('FCC_A1', {{'CR', 'FE', 'NI'}, {'VA'}}, 0, [10000, 10], '1999Mie')
        Lpar('FCC_A1', {{'CR', 'FE', 'NI'}, {'VA'}}, 1, -6500, '1999Mie')
        Lpar('FCC_A1', {{'CR', 'FE', 'NI'}, {'VA'}}, 2, 48000, '1999Mie')
        Lpar('HCP_A3', {{'CR', 'FE'}, {'VA'}}, 0, [10833, -7.477], '1992Lee')
        series_par('TC', 'BCC_A2', {{'CR'}, {'VA'}}, 0, -311.5, '91Din')
        series_par('BMAGN', 'BCC_A2', {{'CR'}, {'VA'}}, 0, 0.008, '91Din')
        series_par('TC', 'BCC_A2', {{'FE'}, {'VA'}}, 0, 1043, '79Agr')
        series_par('BMAGN', 'BCC_A2', {{'FE'}, {'VA'}}, 0, 2.22, '79Agr')
        series_par('TC', 'BCC_A2', {{'CR', 'FE'}, {'VA'}}, 0, 1650, '1987And')
        series_par('TC', 'BCC_A2', {{'CR', 'FE'}, {'VA'}}, 1, 550, '1987And')
        series_par('BMAGN', 'BCC_A2', {{'CR', 'FE'}, {'VA'}}, 0, -0.85, '1987And')
        series_par('G', 'SIGMA', {{'FE'}, {'CR'}, {'CR'}}, 0, [92300, -95.96], '1987And')
        series_par('G', 'SIGMA', {{'FE'}, {'CR'}, {'FE'}}, 0, [117300, -95.96], '1987And')
        series_par('G', 'SIGMA', {{'NI'}, {'CR'}, {'CR'}}, 0, [180000, -170], '1999Mie')
        };
    database = dm.database(elements, species, [], phases, parameters);
end

function parameter = series_par(kind, phase_name, constituents, degree, coefficients, ref)
    row = zeros(1, 8);
    coefficients = double(coefficients(:).');
    row(1:numel(coefficients)) = coefficients;
    dm = calphad.data_model;
    parameter = dm.parameter_record(kind, phase_name, constituents, degree, ...
        dm.piece(300, 6000, row), ref);
end

function parameter = Lpar(phase_name, constituents, degree, coefficients, ref)
    parameter = calphad.mixing.L_parameter( ...
        phase_name, constituents, degree, coefficients, ref, 300, 6000);
end
