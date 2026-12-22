import urllib.request, urllib.parse, re, time, json, sys

queries = [
 ('all','"linear complexity" AND "reciprocal"'),
 ('all','"linear complexity" AND "1/p"'),
 ('all','"linear complexity" AND "complementary" AND "period"'),
 ('all','Midy AND LFSR'),
 ('all','Midy AND complexity'),
 ('all','"complementary" AND "LFSR" AND "period"'),
 ('all','"linear complexity" AND "binary expansion"'),
 ('all','"linear complexity" AND "fraction"'),
 ('all','"linear complexity" AND "digit expansion"'),
 ('all','"linear complexity" AND "period of 1/p"'),
]

out = []
for st,q in queries:
    url='https://arxiv.org/search/?searchtype='+st+'&query='+urllib.parse.quote(q)+'&size=50'
    try:
        d=urllib.request.urlopen(url,timeout=40).read().decode('utf-8','replace')
        no=bool(re.findall(r'produced no results',d))
        tot=re.search(r'of ([0-9,]+) results',d)
        titles=re.findall(r'<p class="title is-5 mathjax">\s*(.*?)\s*</p>',d,re.S)
        titles=[re.sub(r'<[^>]+>','',t).strip() for t in titles]
        out.append({'q':q,'no_results':no,'total':tot.group(1) if tot else None,'titles':titles[:12]})
    except Exception as e:
        out.append({'q':q,'err':str(e)})
    time.sleep(4)

with open('ath/research/hlc_lit/arxiv_queries.json','w') as f:
    json.dump(out,f,ensure_ascii=False,indent=1)
for o in out:
    print('Q:',o.get('q'),'| none:',o.get('no_results'),'| total:',o.get('total'),'| err:',o.get('err'))
    for t in o.get('titles',[]):
        print('   -',t[:140])
