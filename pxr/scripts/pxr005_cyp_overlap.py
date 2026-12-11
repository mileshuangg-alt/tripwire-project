import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
from rdkit.Chem import inchi
def keys(smiles):
    out=[]
    for s in smiles:
        m=Chem.MolFromSmiles(s) if isinstance(s,str) else None
        out.append(inchi.MolToInchiKey(m) if m else None)
    return out
px=pd.read_csv('pxr/data/openadmet_pxr_release_2026-11-15/pxr-challenge_TRAIN.csv')
cy=pd.read_csv('cyp/data/cyp-challenge-TRAIN_inhibition.csv')
scol=[c for c in cy.columns if c.upper()=='SMILES'][0]
pk=keys(px['SMILES']); ck=keys(cy[scol])
px['ik']=pk; cy['ik']=ck
print('pxr rows',len(px),'unparsed',px.ik.isna().sum(),'cyp rows',len(cy),'cyp unique ik',cy.ik.nunique(),'unparsed',cy.ik.isna().sum())
full=set(px.ik.dropna())&set(cy.ik.dropna())
print('full InChIKey overlap (unique structures):',len(full), 'pxr rows in overlap:',px.ik.isin(full).sum())
b1=lambda s:{k.split('-')[0] for k in s if k}
con=b1(px.ik)&b1(cy.ik)
print('connectivity-block overlap:',len(con),'pxr rows:',px.ik.map(lambda k:k.split('-')[0] if k else None).isin(con).sum())
