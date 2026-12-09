#!/usr/bin/env python3
"""Metadata-only, deterministic candidate panel. Python 3.10+, standard library."""
import argparse, csv, gzip, re, pathlib, collections as C, hashlib, json, sqlite3, sys, tarfile
MISSING={'','na','n/a','none','null','not applicable','not available','not provided','unknown','-'}
TYPE_NEG=MISSING|{'not type material','not type strain','not type','no','false'}

def clean(v):
    v=(v or '').strip(); return '' if v.lower() in MISSING else v

def accession(v):
    m=re.search(r'GC[AF]_\d+\.\d+',v or ''); return m.group() if m else ''

def base(v): return v.split('.')[0]

def aliases(v):
    out=set()
    for part in re.split(r'[;,=|]',clean(v)):
        part=re.sub(r'^\s*(strain|isolate|culture collection)\s*[:=]?\s*','',part,flags=re.I)
        token=re.sub(r'[^a-z0-9]','',part.lower())
        if len(token)>=2 and token not in MISSING and token not in {'type','strain','isolate','wildtype'}: out.add(token)
    return out

def rank(v): return re.sub(r'^[a-z]__','',clean(v))

def lineage(v): return [rank(x) for x in v.split(';')]

def h(seed,*items): return hashlib.sha256(('|'.join([str(seed),*map(str,items)])).encode()).hexdigest()

def table(path, required=()):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt',encoding='utf-8-sig',newline='') as f:
        for line in f:
            line=line.rstrip('\r\n').lstrip()
            if not line: continue
            if line.startswith('#'):
                line=line[1:].lstrip()
                if line.split('\t',1)[0].strip() != 'assembly_accession': continue
            cols=[x.strip() for x in line.split('\t')]
            break
        else: raise ValueError(f'Empty file: {path}')
        missing=set(required)-set(cols)
        if missing: raise ValueError(f'{path}: missing columns {missing}; found {cols}')
        for row in csv.DictReader(f,fieldnames=cols,delimiter='\t'):
            if None in row: raise ValueError(f'{path}: malformed row')
            yield row

def write(path,rows,fields):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore',lineterminator='\n'); w.writeheader(); w.writerows(rows)

def choose_col(cols,choices):
    d={re.sub(r'[^a-z0-9]','',x.lower()):x for x in cols}
    for k in choices:
        if k in d:return d[k]
    raise ValueError(f'Cannot identify {choices} in {cols}; use explicit column arguments')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--type-ids',required=True,type=pathlib.Path); p.add_argument('--taxonomy',required=True,type=pathlib.Path)
    p.add_argument('--metadata',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path)
    for name in ('accession','species','genus','phylum','domain'):p.add_argument('--'+name+'-column')
    p.add_argument('--species',type=int,default=500);p.add_argument('--isolates',type=int,default=5);p.add_argument('--reserve',type=int,default=1);p.add_argument('--seed',type=int,default=30495)
    p.add_argument('--completeness',type=float,default=90);p.add_argument('--contamination',type=float,default=5)
    a=p.parse_args(); o=a.out; o.mkdir(parents=True,exist_ok=True)
    if a.species<2 or a.isolates<2 or a.reserve<0: p.error('invalid sampling targets')
    original={x.strip() for x in a.type_ids.read_text().splitlines() if x.strip()}
    if not original or any(accession(x)!=x or not x.startswith('GCA_') for x in original): raise ValueError('Expected versioned GCA IDs, one per line')
    tr=table(a.taxonomy); first=next(tr); cols=list(first)
    options={'accession':['assemblyaccession','accession','gca','gcaaccession','genome','genomeid','assembly','assemblyid','gcaid','genomeaccession','genomeassembly','id'],'species':['species','s'],'genus':['genus','g'],'phylum':['phylum','p'],'domain':['domain','superkingdom','kingdom','d']}
    names={k:getattr(a,k+'_column') or choose_col(cols,v) for k,v in options.items()}
    import itertools
    frozen={}
    for r in itertools.chain([first],tr):
        acc=accession(r[names['accession']]);
        if acc not in original:continue
        if acc in frozen:raise ValueError('Duplicate frozen taxonomy accession '+acc)
        frozen[acc]={k:rank(r[names[k]]) for k in ('species','genus','phylum','domain')}
    if len(frozen)!=len(original):raise ValueError(f'Frozen taxonomy coverage {len(frozen)}/{len(original)}; resolve before selection')
    ncbi=a.metadata/'assembly_summary_genbank.txt'
    req=('assembly_accession','species_taxid','biosample','bioproject','infraspecific_name','isolate','relation_to_type_material','version_status','genome_rep','assembly_level','gbrs_paired_asm','paired_asm_comp','ftp_path','excluded_from_refseq')
    # Pass 1: exact original assembly mappings. Never silently upgrade versions.
    anchors={}; alloriginalbases={base(x) for x in original}
    for r in table(ncbi,req):
        if r['assembly_accession'] in original:anchors[r['assembly_accession']]=r
    groups=C.defaultdict(list)
    for acc,t in frozen.items():groups[(t['domain'],t['phylum'],t['genus'],t['species'])].append(acc)
    taxidgroups=C.defaultdict(list); audit=[]
    for key,ids in groups.items():
        tids={clean(anchors[x]['species_taxid']) for x in ids if x in anchors}-{''}
        reason='eligible' if len(tids)==1 and all(key) else 'missing_or_conflicting_current_taxid'
        if reason=='eligible':taxidgroups[next(iter(tids))].append(key)
        audit.append(dict(zip(('domain','phylum','genus','species'),key))|{'type_count':len(ids),'exact_type_matches':sum(x in anchors for x in ids),'current_species_taxid':';'.join(sorted(tids)),'status':reason})
    good={tid:keys[0] for tid,keys in taxidgroups.items() if len(keys)==1}
    for r in audit:
        if r['status']=='eligible' and r['current_species_taxid'] not in good:r['status']='multiple_frozen_species_share_current_taxid'
    # Record current species names and synonyms separately from the frozen labels.
    taxnames=C.defaultdict(set); scientific={}
    td=a.metadata/'taxdump.tar.gz'
    if td.exists():
        with tarfile.open(td,'r:gz') as tf:
            f=tf.extractfile('names.dmp')
            for line in f:
                parts=[x.strip() for x in line.decode('utf-8').split('|')]
                if len(parts)<4 or parts[0] not in good:continue
                if parts[3] in {'scientific name','synonym','equivalent name','genbank synonym','basionym'}:taxnames[parts[0]].add(parts[1].casefold())
                if parts[3]=='scientific name':scientific[parts[0]]=parts[1]
    # Keep all known type aliases and BioSamples, even if assemblies are not selected.
    type_alias=C.defaultdict(set); type_bs=set(); type_gcf=set()
    for acc,r in anchors.items():
        tid=r['species_taxid'];type_alias[tid]|=aliases(r['infraspecific_name'])|aliases(r['isolate']);
        if clean(r['biosample']):type_bs.add(r['biosample'])
        if accession(r['gbrs_paired_asm']):type_gcf.add(base(r['gbrs_paired_asm']))
    # SQLite avoids loading the millions of assembly rows into RAM.
    dbpath=o/'candidate_cache.sqlite';
    if dbpath.exists():raise SystemExit('Output already contains cache; use a new output directory')
    db=sqlite3.connect(dbpath); db.execute('create table candidates (gca text primary key, gcf text, tid text, data text)');db.execute('create index gcf_idx on candidates(gcf)')
    counts=C.Counter()
    for r in table(ncbi,req):
        tid=r['species_taxid'];acc=r['assembly_accession'];
        if tid not in good:continue
        counts['ncbi_rows_in_target_species']+=1
        if r['relation_to_type_material'].strip().lower() not in TYPE_NEG:
            type_alias[tid]|=aliases(r['infraspecific_name'])|aliases(r['isolate']);
            if clean(r['biosample']):type_bs.add(r['biosample'])
            continue
        if base(acc) in alloriginalbases or base(r['gbrs_paired_asm']) in type_gcf:counts['original_accession']+=1;continue
        if r['version_status'].lower()!='latest' or r['genome_rep'].lower()!='full' or not clean(r['ftp_path']):counts['not_current_full']+=1;continue
        if not clean(r['biosample']) or not clean(r['bioproject']) or not (aliases(r['infraspecific_name'])|aliases(r['isolate'])):counts['insufficient_isolate_metadata']+=1;continue
        # Conservative exclusion of explicitly flagged assemblies. No positive RefSeq requirement.
        if clean(r['excluded_from_refseq']):counts['refseq_exclusion_flag']+=1;continue
        gcf=accession(r['gbrs_paired_asm']) if r['paired_asm_comp'].lower()=='identical' else ''
        db.execute('insert into candidates values (?,?,?,?)',(acc,gcf,tid,json.dumps(r)));counts['ncbi_candidate']+=1
    db.commit()
    # Match GTDB exact GCA or explicitly identical GCF counterpart. Never join merely by digits.
    fields=['gca','gcf','species_taxid','domain','phylum','genus','frozen_species','ncbi_organism_name','biosample','bioproject','strain','isolate','assembly_level','ftp_path','gtdb_accession','gtdb_species','gtdb_taxonomy','checkm2_completeness','checkm2_contamination','gtdb_type_designation','gtdb_type_designation_ncbi_taxa','ncbi_type_material_designation','ncbi_genome_category','strain_tokens','type_assemblies','current_ncbi_species','ncbi_name_mapping','gtdb_relation_to_type','genome_size','contig_count','n50_contigs','isolation_source','collection_date','country','role','review_status','review_evidence']
    candidates=C.defaultdict(list); gtanchor={}; paired_anchors={r['gbrs_paired_asm']:acc for acc,r in anchors.items() if r['paired_asm_comp'].lower()=='identical' and accession(r['gbrs_paired_asm'])}
    gtdbreq=('accession','gtdb_taxonomy','checkm2_completeness','checkm2_contamination','gtdb_type_designation_ncbi_taxa','ncbi_type_material_designation','ncbi_genome_category')
    for fn in ('bac120_metadata_r232.tsv.gz','ar53_metadata_r232.tsv.gz'):
        for g in table(a.metadata/fn,gtdbreq):
            acc=accession(g['accession']); gl=lineage(g['gtdb_taxonomy']); gs=gl[-1] if len(gl)==7 else ''
            if acc in anchors or acc in paired_anchors:
                anchor=acc if acc in anchors else paired_anchors[acc]
                gtanchor[anchor]=gs
                type_alias[anchors[anchor]['species_taxid']]|=aliases(g.get('ncbi_strain_identifiers',''))|aliases(g.get('ncbi_isolate',''))
            column='gca' if acc.startswith('GCA_') else 'gcf'
            rows=db.execute(f'select data from candidates where {column}=?',(acc,)).fetchall()
            for (data,) in rows:
                r=json.loads(data);tid=r['species_taxid'];key=good[tid]
                if any(g.get(k,'').strip().lower() not in TYPE_NEG for k in ('gtdb_type_designation','gtdb_type_designation_ncbi_taxa','ncbi_type_material_designation')) or g.get('gtdb_species_type_strain','').lower() in {'t','true','yes','1'}:
                    type_alias[tid]|=aliases(r['infraspecific_name'])|aliases(r['isolate'])|aliases(g.get('ncbi_strain_identifiers',''))
                    if clean(r['biosample']):type_bs.add(r['biosample'])
                    counts['gtdb_type_flag']+=1;continue
                category=clean(g['ncbi_genome_category']).lower()
                if category and category not in {'isolate','isolate genome'}:counts['not_isolate_category']+=1;continue
                if not gs:counts['missing_gtdb_species']+=1;continue
                try: comp=float(g['checkm2_completeness']);cont=float(g['checkm2_contamination'])
                except (ValueError,TypeError):counts['missing_checkm2']+=1;continue
                if not (a.completeness<=comp<=100 and 0<=cont<=a.contamination):counts['quality_fail']+=1;continue
                tokens=aliases(r['infraspecific_name'])|aliases(r['isolate'])|aliases(g.get('ncbi_strain_identifiers',''))
                if r['biosample'] in type_bs or tokens&type_alias[tid]:counts['possible_type_duplicate']+=1;continue
                candidates[tid].append(dict(zip(('domain','phylum','genus','frozen_species'),key))|dict(gca=r['assembly_accession'],gcf=r['gbrs_paired_asm'],species_taxid=tid,ncbi_organism_name=r.get('organism_name',''),biosample=r['biosample'],bioproject=r['bioproject'],strain=r['infraspecific_name'],isolate=r['isolate'],assembly_level=r['assembly_level'],ftp_path=r['ftp_path'],gtdb_accession=g['accession'],gtdb_species=gs,gtdb_taxonomy=g['gtdb_taxonomy'],checkm2_completeness=comp,checkm2_contamination=cont,gtdb_type_designation=g.get('gtdb_type_designation',''),gtdb_type_designation_ncbi_taxa=g['gtdb_type_designation_ncbi_taxa'],ncbi_type_material_designation=g['ncbi_type_material_designation'],ncbi_genome_category=category,strain_tokens=';'.join(sorted(tokens)),type_assemblies=len(groups[key]),current_ncbi_species=scientific.get(tid,''),ncbi_name_mapping=('exact_or_synonym' if key[3].casefold() in taxnames[tid] else 'review_name_change_or_missing'),genome_size=g.get('genome_size',''),contig_count=g.get('contig_count',''),n50_contigs=g.get('n50_contigs',''),isolation_source=g.get('ncbi_isolation_source',''),collection_date=g.get('ncbi_date',''),country=g.get('ncbi_country',''),review_status='pending',review_evidence=''))
    db.close()
    # Independent isolate proxies; use project diversity first and deterministic seeded ordering.
    panels={}; inv=[]
    for tid,key in good.items():
        pool=candidates[tid]; unique={}
        for r in sorted(pool,key=lambda x:(x['gtdb_accession'].startswith('GB_'),h(a.seed,x['gtdb_accession']))):
            if r['biosample'] in type_bs or (set(r['strain_tokens'].split(';'))-{''})&type_alias[tid]:
                counts['late_type_alias_conflict']+=1;continue
            unique.setdefault(r['gca'],r)
        refs={gtanchor[x] for x in groups[key] if gtanchor.get(x)}
        used_bs=set();used_tokens=set();used_projects=set(); selected=[]
        remaining=sorted(unique.values(),key=lambda x:h(a.seed,x['gca']))
        while remaining and len(selected)<a.isolates+a.reserve:
            # Prefer different BioProjects, not maximum completeness or concordant GTDB labels.
            idx=next((i for i,x in enumerate(remaining) if x['bioproject'] not in used_projects),0)
            x=remaining.pop(idx); tokens=set(x['strain_tokens'].split(';'))-{''}
            if x['biosample'] in used_bs or tokens&used_tokens:continue
            used_bs.add(x['biosample']);used_tokens|=tokens;used_projects.add(x['bioproject'])
            x['gtdb_relation_to_type']='unresolved_type_mapping' if len(refs)!=1 else ('same_cluster' if x['gtdb_species'] in refs else 'different_cluster')
            selected.append(x)
        if len(selected)>=a.isolates:panels[tid]=selected
        inv.append(dict(zip(('domain','phylum','genus','species'),key))|dict(species_taxid=tid,type_assemblies=len(groups[key]),current_exact_anchors=sum(x in anchors for x in groups[key]),quality_candidates=len(unique),independent_candidates_up_to_target=len(selected),eligible=int(tid in panels),gtdb_type_species=';'.join(sorted(refs))))
    if a.species == len(panels):
        # Exhaustive eligible panel: do not cap species per genus.
        chosen=sorted(panels, key=lambda t: (good[t], t))
    elif a.species > len(panels):
        raise RuntimeError('Requested species exceed eligible species')
    else:
        # Two species per genus guarantees a within-genus negative comparison. At most four per genus.
        genera=C.defaultdict(list)
        for tid in panels:genera[good[tid][:3]].append(tid)
        buckets=C.defaultdict(list)
        for g,tids in genera.items():
            if len(tids)<2:continue
            tids.sort(key=lambda t:h(a.seed,t))
            singles=[t for t in tids if len(groups[good[t]])==1];multis=[t for t in tids if len(groups[good[t]])>1]
            first=[singles[0],multis[0]] if singles and multis else tids[:2]
            rest=[t for t in tids if t not in first]
            buckets[g[:2]].append((g,first,rest[:2]))
        for k in buckets:buckets[k].sort(key=lambda z:h(a.seed,*z[0]))
        chosen=[]; deferred=[]; keys=sorted(buckets,key=lambda k:h(a.seed,*k))
        # Round-robin phylum/domain strata; two species per genus in first pass.
        while len(chosen)+2<=a.species and any(buckets.values()):
            for k in keys:
                if not buckets[k] or len(chosen)+2>a.species:continue
                g,first,rest=buckets[k].pop(0);chosen.extend(first);deferred.extend(rest)
        for tid in deferred:
            if len(chosen)>=a.species:break
            chosen.append(tid)
    out=[]; bs=set();
    for tid in chosen:
        retained=[]
        for r in panels[tid]:
            if r['biosample'] in bs:continue
            retained.append(r);bs.add(r['biosample'])
        if len(retained)<a.isolates:raise RuntimeError('Cross-species BioSample conflict; resolve before releasing list')
        for i,r in enumerate(retained):r['role']='primary_candidate' if i<a.isolates else 'reserve_candidate';out.append(r)
    write(o/'type_anchor_manifest.tsv',[dict(gca=x,**frozen[x],current_species_taxid=anchors.get(x,{}).get('species_taxid',''),gtdb_species=gtanchor.get(x,''),biosample=anchors.get(x,{}).get('biosample',''),strain=anchors.get(x,{}).get('infraspecific_name','')) for t in chosen for x in sorted(groups[good[t]])],['gca','domain','phylum','genus','species','current_species_taxid','gtdb_species','biosample','strain'])
    write(o/'anchor_mapping_audit.tsv',audit,['domain','phylum','genus','species','type_count','exact_type_matches','current_species_taxid','status'])
    write(o/'species_inventory.tsv',inv,['domain','phylum','genus','species','species_taxid','type_assemblies','current_exact_anchors','quality_candidates','independent_candidates_up_to_target','eligible','gtdb_type_species'])
    write(o/'candidate_manifest.tsv',out,fields)
    for role,fn in [('primary_candidate','candidate_gca_ids.txt'),('reserve_candidate','reserve_gca_ids.txt')]:
        ids=[r['gca'] for r in out if r['role']==role];(o/fn).write_text(''.join(x+'\n' for x in ids))
    if len({r['gca'] for r in out})!=len(out):raise RuntimeError('Duplicate GCA')
    summary={'parameters':{k:str(v) if isinstance(v,pathlib.Path) else v for k,v in vars(a).items()},'original_ids':len(original),'exact_current_original_ids':len(anchors),'species_selected':len(chosen),'primary_candidates':sum(r['role']=='primary_candidate' for r in out),'reserve_candidates':sum(r['role']=='reserve_candidate' for r in out),'eligible_species_with_enough_isolates':len(panels),'selected_strata':dict(C.Counter('|'.join(good[t][:2]) for t in chosen)),'single_type_species':sum(len(groups[good[t]])==1 for t in chosen),'filter_counts':dict(counts),'status':'metadata candidates; manual lineage verification required'}
    (o/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
