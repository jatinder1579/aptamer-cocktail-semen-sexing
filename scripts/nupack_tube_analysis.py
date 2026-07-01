import pandas as pd
from collections import Counter
from nupack import Strand, Tube, Model, SetSpec, tube_analysis

# Input aptamer sequences and identifiers
# Example- for sequence ATGC named Apt1 and CAGC named Apt2 you should input
# seqs = ['ATGC', 'CAGC'] and strand_names = ['Apt1', 'Apt2']
seqs = []
strand_names = ['Apt1', 'Apt2', 'Apt3', 'Apt4', 'Apt5']

# NUPACK model parameters
model = Model(material='dna', celsius=28, ensemble='stacking', sodium=0.14, magnesium=0.005)
concentration = 3.75e-7         # 375 nM strand concentration
concentration_cutoff = 1e-10    # ignore complexes below this concentration
output_filename = 'aptamer_analysis_with_both_fractions.xlsx'

def compute_tube_free_energy(results, tube_result):
    """Calculate tube ensemble free energy as weighted average of complex free energies."""
    total_conc = sum(tube_result.complex_concentrations.values())
    if total_conc == 0:
        return float('nan')
    tube_free_energy = 0.0
    for cx, cx_res in results.complexes.items():
        conc = tube_result.complex_concentrations.get(cx, 0.0)
        if conc < concentration_cutoff:
            continue
        G_i = cx_res.free_energy
        if G_i is None:
            continue
        tube_free_energy += (conc / total_conc) * G_i
    return tube_free_energy

def format_complex_name(name):
    """Replace '+' with '_' for consistency."""
    return name.replace('+', '_')

with pd.ExcelWriter(output_filename, engine='xlsxwriter') as writer:
    # ----------------------------
    # Multi-aptamer tube analysis
    # ----------------------------
    strands = [Strand(seq, name) for seq, name in zip(seqs, strand_names)]
    tube = Tube(strands={s: concentration for s in strands},
                complexes=SetSpec(max_size=5),
                name='All_Aptamers')
    results = tube_analysis(tubes=[tube], model=model, compute=['pfunc', 'mfe'])
    tube_result = results[tube]

    # Complex-level data
    complex_data = []
    total_complex_conc = sum(tube_result.complex_concentrations.values())
    for cx, cx_res in results.complexes.items():
        conc = tube_result.complex_concentrations.get(cx, 0.0)
        if conc < concentration_cutoff:
            continue
        mfe_entry = (cx_res.mfe or [None])[0]
        mfe_energy = mfe_entry.energy if mfe_entry else float('nan')
        complex_data.append({
            'complex_name': format_complex_name(cx.name),
            'concentration_M': conc,
            'concentration_nM': conc * 1e9,
            'fraction_of_complexes_%': (conc / total_complex_conc * 100) if total_complex_conc > 0 else float('nan'),
            'ensemble_dG_kcal_mol': cx_res.free_energy,
            'mfe_structure': mfe_entry.structure if mfe_entry else 'N/A',
            'mfe_dG_kcal_mol': mfe_energy
        })

    # Compute total dimer/trimer fractions at complex level
    total_dimer_conc = sum(
        tube_result.complex_concentrations[cx]
        for cx in results.complexes
        if len(cx.strands) == 2
    )
    total_trimer_conc = sum(
        tube_result.complex_concentrations[cx]
        for cx in results.complexes
        if len(cx.strands) == 3
    )
    total_dimer_frac_complex = (total_dimer_conc / total_complex_conc * 100) if total_complex_conc > 0 else float('nan')
    total_trimer_frac_complex = (total_trimer_conc / total_complex_conc * 100) if total_complex_conc > 0 else float('nan')

    # Add total_dimer_% and total_trimer_% columns for each complex
    for row in complex_data:
        count = row['complex_name'].count('_') + 1
        row['total_dimer_%'] = total_dimer_frac_complex if count == 2 else ''
        row['total_trimer_%'] = total_trimer_frac_complex if count == 3 else ''

    df_complexes = pd.DataFrame(sorted(complex_data, key=lambda d: d['mfe_dG_kcal_mol'], reverse=True))

    # Append summary rows for complex-level totals
    summary_complex = pd.DataFrame([
        {
            'complex_name': 'Total_Dimers',
            'concentration_M': total_dimer_conc,
            'concentration_nM': total_dimer_conc * 1e9,
            'fraction_of_complexes_%': total_dimer_frac_complex,
            'ensemble_dG_kcal_mol': '',
            'mfe_structure': '',
            'mfe_dG_kcal_mol': '',
            'total_dimer_%': total_dimer_frac_complex,
            'total_trimer_%': ''
        },
        {
            'complex_name': 'Total_Trimers',
            'concentration_M': total_trimer_conc,
            'concentration_nM': total_trimer_conc * 1e9,
            'fraction_of_complexes_%': total_trimer_frac_complex,
            'ensemble_dG_kcal_mol': '',
            'mfe_structure': '',
            'mfe_dG_kcal_mol': '',
            'total_dimer_%': '',
            'total_trimer_%': total_trimer_frac_complex
        }
    ])
    df_complexes = pd.concat([df_complexes, summary_complex], ignore_index=True)

    # Strand-level breakdown
    total_strand_conc = Counter()
    dimer_strand_conc = Counter()
    trimer_strand_conc = Counter()
    bound_strand_conc = Counter()
    for cx, conc in tube_result.complex_concentrations.items():
        names = [s.name for s in cx.strands]
        counts = Counter(names)
        n_strands = len(cx.strands)
        for name, count in counts.items():
            total_strand_conc[name] += conc * count
            if n_strands == 2:
                dimer_strand_conc[name] += conc * count
            if n_strands == 3:
                trimer_strand_conc[name] += conc * count
            if n_strands > 1:
                bound_strand_conc[name] += conc * count

    grand_total_strand_conc = sum(total_strand_conc.values())
    grand_total_dimer_strand = sum(dimer_strand_conc.values())
    grand_total_trimer_strand = sum(trimer_strand_conc.values())
    total_dimer_frac_strand = (grand_total_dimer_strand / grand_total_strand_conc * 100) if grand_total_strand_conc > 0 else 0.0
    total_trimer_frac_strand = (grand_total_trimer_strand / grand_total_strand_conc * 100) if grand_total_strand_conc > 0 else 0.0

    # Build strand-fraction rows
    fraction_rows = []
    for name in strand_names:
        total = total_strand_conc[name]
        bound = bound_strand_conc[name]
        dimers = dimer_strand_conc[name]
        trimers = trimer_strand_conc[name]
        fraction_rows.extend([
            {
                'complex_name': f'StrandFraction_bound_{name}',
                'concentration_M': (bound/total*100) if total>0 else 0.0,
                'concentration_nM': (bound/total*concentration*1e9) if total>0 else 0.0,
                'ensemble_dG_kcal_mol': 'Total Bound'
            },
            {
                'complex_name': f'StrandFraction_dimers_{name}',
                'concentration_M': (dimers/total*100) if total>0 else 0.0,
                'concentration_nM': (dimers/total*concentration*1e9) if total>0 else 0.0,
                'ensemble_dG_kcal_mol': 'Dimers'
            },
            {
                'complex_name': f'StrandFraction_trimers_{name}',
                'concentration_M': (trimers/total*100) if total>0 else 0.0,
                'concentration_nM': (trimers/total*concentration*1e9) if total>0 else 0.0,
                'ensemble_dG_kcal_mol': 'Trimers'
            }
        ])

    # Append grand totals for strand-level
    fraction_rows.extend([
        {
            'complex_name': 'Total_Dimer_Fraction_Strand',
            'concentration_M': total_dimer_frac_strand,
            'concentration_nM': grand_total_dimer_strand*1e9,
            'ensemble_dG_kcal_mol': 'Total Dimers (%)'
        },
        {
            'complex_name': 'Total_Trimer_Fraction_Strand',
            'concentration_M': total_trimer_frac_strand,
            'concentration_nM': grand_total_trimer_strand*1e9,
            'ensemble_dG_kcal_mol': 'Total Trimers (%)'
        }
    ])
    df_fractions = pd.DataFrame(fraction_rows)

    # Combine and write All_Aptamers sheet
    df_all = pd.concat([df_complexes, df_fractions], ignore_index=True)
    tube_dG = compute_tube_free_energy(results, tube_result)
    df_all = pd.concat([df_all, pd.DataFrame([{
        'complex_name': 'Tube_ensemble_dG',
        'concentration_M': None,
        'concentration_nM': None,
        'ensemble_dG_kcal_mol': tube_dG,
        'mfe_structure': '',
        'mfe_dG_kcal_mol': '',
        'total_dimer_%': '',
        'total_trimer_%': ''
    }])], ignore_index=True)
    df_all.to_excel(writer, sheet_name='All_Aptamers', index=False)

    # ----------------------------
    # Single-aptamer tube analyses
    # ----------------------------
    for seq, name in zip(seqs, strand_names):
        aptamer = Strand(seq, name)
        tube = Tube(strands={aptamer: concentration},
                    complexes=SetSpec(max_size=5),
                    name=f'Tube_{name}')
        results = tube_analysis(tubes=[tube], model=model, compute=['pfunc', 'mfe'])
        tube_result = results[tube]

        complex_data = []
        total_conc = concentration
        dimer_conc, trimer_conc, bound_conc = 0.0, 0.0, 0.0

        for cx, cx_res in results.complexes.items():
            conc = tube_result.complex_concentrations.get(cx, 0.0)
            if conc < concentration_cutoff:
                continue
            mfe_entry = (cx_res.mfe or [None])[0]
            mfe_energy = mfe_entry.energy if mfe_entry else float('nan')
            complex_data.append({
                'complex_name': format_complex_name(cx.name),
                'concentration_M': conc,
                'concentration_nM': conc*1e9,
                'fraction_of_complexes_%': (conc/total_conc*100) if total_conc>0 else float('nan'),
                'ensemble_dG_kcal_mol': cx_res.free_energy,
                'mfe_structure': mfe_entry.structure if mfe_entry else 'N/A',
                'mfe_dG_kcal_mol': mfe_energy
            })
            n = len(cx.strands)
            bound_conc += conc * n if n>1 else 0
            dimer_conc += conc * n if n==2 else 0
            trimer_conc += conc * n if n==3 else 0

        # Complex-level totals for single-aptamer tube
        total_complex_conc = sum(tube_result.complex_concentrations.values())
        total_dimer_frac_cx = (sum(tube_result.complex_concentrations[cx]
                                   for cx in results.complexes if len(cx.strands)==2)
                               / total_complex_conc * 100) if total_complex_conc>0 else 0
        total_trimer_frac_cx = (sum(tube_result.complex_concentrations[cx]
                                    for cx in results.complexes if len(cx.strands)==3)
                                / total_complex_conc * 100) if total_complex_conc>0 else 0

        df = pd.DataFrame(sorted(complex_data, key=lambda d: d['mfe_dG_kcal_mol'], reverse=True))
        summary_cx = pd.DataFrame([
            {'complex_name': 'Total_Dimers',
             'concentration_M': sum(tube_result.complex_concentrations[cx] for cx in results.complexes if len(cx.strands)==2),
             'concentration_nM': sum(tube_result.complex_concentrations[cx] for cx in results.complexes if len(cx.strands)==2)*1e9,
             'fraction_of_complexes_%': total_dimer_frac_cx,
             'ensemble_dG_kcal_mol': '',
             'mfe_structure': '',
             'mfe_dG_kcal_mol': ''},
            {'complex_name': 'Total_Trimers',
             'concentration_M': sum(tube_result.complex_concentrations[cx] for cx in results.complexes if len(cx.strands)==3),
             'concentration_nM': sum(tube_result.complex_concentrations[cx] for cx in results.complexes if len(cx.strands)==3)*1e9,
             'fraction_of_complexes_%': total_trimer_frac_cx,
             'ensemble_dG_kcal_mol': '',
             'mfe_structure': '',
             'mfe_dG_kcal_mol': ''}
        ])
        df = pd.concat([df, summary_cx], ignore_index=True)

        # Strand-level fractions for single-aptamer
        frac_bound = bound_conc/total_conc*100
        frac_dimers = dimer_conc/total_conc*100
        frac_trimers= trimer_conc/total_conc*100
        frac_df = pd.DataFrame([
            {'complex_name':'StrandFraction_bound',
             'concentration_M':frac_bound,
             'concentration_nM':bound_conc*1e9,
             'ensemble_dG_kcal_mol':'Total Bound'},
            {'complex_name':'StrandFraction_dimers',
             'concentration_M':frac_dimers,
             'concentration_nM':dimer_conc*1e9,
             'ensemble_dG_kcal_mol':'Dimers'},
            {'complex_name':'StrandFraction_trimers',
             'concentration_M':frac_trimers,
             'concentration_nM':trimer_conc*1e9,
             'ensemble_dG_kcal_mol':'Trimers'},
            {'complex_name':'Total_Dimer_Fraction_Strand',
             'concentration_M':frac_dimers,
             'concentration_nM':dimer_conc*1e9,
             'ensemble_dG_kcal_mol':'Total Dimers (%)'},
            {'complex_name':'Total_Trimer_Fraction_Strand',
             'concentration_M':frac_trimers,
             'concentration_nM':trimer_conc*1e9,
             'ensemble_dG_kcal_mol':'Total Trimers (%)'}
        ])
        df = pd.concat([df, frac_df], ignore_index=True)

        # Tube-level free energy
        tube_dG = compute_tube_free_energy(results, tube_result)
        df = pd.concat([df, pd.DataFrame([{
            'complex_name': 'Tube_ensemble_dG',
            'concentration_M': None,
            'concentration_nM': None,
            'ensemble_dG_kcal_mol': tube_dG,
            'mfe_structure': '',
            'mfe_dG_kcal_mol': ''
        }])], ignore_index=True)

        df.to_excel(writer, sheet_name=name, index=False)

print(f"All analyses with both complex and strand fractions saved to '{output_filename}'.")
