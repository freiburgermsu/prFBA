import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
E = []
E.append(('''              "s16e_vote_calibration", "s16f_vote_extensions"}''',
'''              "s16e_vote_calibration", "s16f_vote_extensions", "s16f2_vote_trees",
              "s16g_vote_flux"}'''))
E.append(('''    """Five refinements of the vote, each against the vote, on the SESOI's scale."""''',
'''    """Five refinements; four against the vote, the tree kernel in its own EC vote (its in-vote
    result on the card), on the SESOI's scale."""'''))
E.append(('''            ("Tree kernel vs tuned identity (outside pilot)", trf["T_minus_I"]["est"], TEAL)''',
'''            ("Tree kernel, its own EC vote (not the vote)", trf["T_minus_I"]["est"], MUTED)'''))
E.append(('''    title(s, "Five refinements: real gains, all small",
          sub=("Genus, redundancy, tree kernel: set on the pilot's groups, confirmed outside them"
               if trf else "Genus and redundancy: chosen on the pilot's groups, confirmed outside "
               "them"))''',
'''    title(s, "Four small gains to the vote; tree weights add none" if trf else
          "Five refinements: real gains, all small",
          sub=("Genus, redundancy: set on the pilot's groups, confirmed outside them, against the vote"
               if trf else "Genus and redundancy: chosen on the pilot's groups, confirmed outside "
               "them"))'''))
E.append(('''    tf = takeaway(s, "All distinguishable from zero; adoption is open", M, BODY_TOP + 4.85,''',
'''    tf = takeaway(s, "Four gains distinguishable from zero; adoption is open" if trf else
                  "All distinguishable from zero; adoption is open", M, BODY_TOP + 4.85,'''))
E.append(('''            (f"Inside the vote, cells it answers ({f['S_minus_CV']['n']:,})",''',
'''            (f"Inside the vote, vs its own τ = 0.02 weights ({f['S_minus_CV']['n']:,})",'''))
E.append(('''        "neighbourhoods: EC numbers, the first 100 hits passing the reliability gate, one per "
        "genome, no family floor. Patristic weights''',
'''        "neighbourhoods: EC numbers, the first 100 hits passing the reliability gate (200 when "
        "fewer than 3 neighbours survive), one per genome, reference genomes of the query's true "
        "domain only (as PICRUSt2's arm), no family floor. Patristic weights'''))
E.append(('''        f"{100 * ss['tip_missing'] / f['S_minus_CV']['n']:.0f}% of those cells have a vote "
        "neighbour missing from the local tree and keep the vote's prediction. "''',
'''        f"{100 * (ss['tip_missing'] + ss['no_tree']) / f['S_minus_CV']['n']:.0f}% of those cells "
        "have no local tree or a vote neighbour missing from it and keep the vote's prediction. "'''))
E.append(('''        "unit and neighbourhood, since the identity kernel on the same neighbourhoods already "
        f"leads it by {blk(ph['below_floor_I_minus_CV_forced'], 3)}. Over all cells, forced to "
        f"answer, the tree vote scores {rd(ph['all_T_minus_picrust2']['a'])} against PICRUSt2's "
        f"{rd(ph['all_T_minus_picrust2']['b'])} ({blk(ph['all_T_minus_picrust2'])}), within the "
        "SESOI; it is an EC-number vote, so it yields no gene-associated genome. On the vote's "
        "answered cells the same neighbourhoods at identity weights already score "
        f"{blk(ph['answered_I_minus_CV'])} above the vote, of which the EC unit is "
        f"{blk(ph['answered_CV_ec_minus_CV'])}. "''',
'''        "unit and neighbourhood (restricted to the query's true domain, unlike the forced "
        "vote's), since the identity kernel on the same neighbourhoods already "
        f"leads it by {blk(ph['below_floor_I_minus_CV_forced'], 3)}. Over all "
        f"{ph['all_T_minus_picrust2']['n']:,} cells outside the pilot, forced to "
        f"answer, the tree vote scores {rd(ph['all_T_minus_picrust2']['a'])} against PICRUSt2's "
        f"{rd(ph['all_T_minus_picrust2']['b'])} on the same cells ({blk(ph['all_T_minus_picrust2'])}), "
        "within the SESOI; it is an EC-number vote, so it yields no gene-associated genome. On the "
        f"vote's {ph['answered_I_minus_CV']['n']:,} answered cells outside the pilot, the same "
        "neighbourhoods at identity weights already score "
        f"{blk(ph['answered_I_minus_CV'])} above the vote, of which the EC unit is "
        f"{blk(ph['answered_CV_ec_minus_CV'])}, against 0.0045 on all 57,021 answered cells. "'''))
apply('/home/freiburger/Documents/prFBA/presentations/make_deck.py', E)
