import json, sys, time, urllib.request
out=sys.argv[1]
url="https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL240&standard_type=IC50&limit=1000&offset=0"
n=0
while url:
    for t in range(5):
        try:
            d=json.load(urllib.request.urlopen(url,timeout=120)); break
        except Exception as e:
            print('retry',t,e,file=sys.stderr); time.sleep(5)
    else: raise SystemExit('failed '+url)
    json.dump(d,open(f'{out}/act_{n:04d}.json','w'))
    print(n,d['page_meta']['total_count'],len(d['activities']),flush=True); n+=1
    nxt=d['page_meta']['next']; url=('https://www.ebi.ac.uk'+nxt) if nxt else None
