"""Build partition_assignment.csv for the pinned hERG file (Tripwire-hERG-001, D067 dated note 2026-12-15).
Rows of herg_karim_drugid.tab are in the order training, external test I, II, III. This script verifies that order
against the three external-test CSVs of the CardioTox GitHub repo (membership mapping only; those CSVs are not stored
here) by InChIKey set equality and label agreement, then writes Drug_ID, partition, InChIKey.
Usage: python -I build_partition_assignment.py <herg_karim_drugid.tab> <ext_pos.csv> <ext_neg.csv> <ext_new.csv> <out.csv>"""
import sys
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
RDLogger.DisableLog('rdApp.*')
tab, pos, neg, new, out = sys.argv[1:6]
df = pd.read_csv(tab, sep='\t')
ik = lambda s: inchi.MolToInchiKey(Chem.MolFromSmiles(s))
df['inchikey'] = [ik(s) for s in df.Drug]
blocks = [('train', 0, 12620, None), ('external_test_I', 12620, 12664, pos), ('external_test_II', 12664, 12705, neg), ('external_test_III', 12705, 13445, new)]
assert len(df) == 13445 and (df.Drug_ID.values == range(len(df))).all()
df['partition'] = ''
for name, a, b, f in blocks:
    seg = df.iloc[a:b]
    if f:
        e = pd.read_csv(f); e['inchikey'] = [ik(s) for s in e.smiles]
        assert set(e.inchikey) == set(seg.inchikey), name
        lab = dict(zip(e.inchikey, e.ACTIVITY))
        assert all(lab[k] == y for k, y in zip(seg.inchikey, seg.Y)), name
    df.iloc[a:b, df.columns.get_loc('partition')] = name
df[['Drug_ID', 'partition', 'inchikey']].to_csv(out, index=False)
print(df.groupby('partition').Y.agg(['count', 'sum']))
