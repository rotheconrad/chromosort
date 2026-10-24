"""Bounded source-bound neighbor flanks; topology and sequence evidence stay distinct."""
from contextlib import closing
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import sqlite3
import tempfile
import time

from . import dotplot, overlaps, read_copies, read_marker_alignment, read_support, sequence_view, unitig_intervals
from .gfa import DomainError, fail, reverse_complement as rc

VERSION = 5
MAX_NEIGHBORS = 8
MAX_SEQUENCE = 2_000_000
MAX_SELECTED_BASES = 8_000_000
MAX_READS = 500
MAX_SCAN_SECONDS = 120
MAX_SCAN_BASES = 6_000_000_000
MAX_ANCHORS = 256
K = 31
LIMITATIONS = [
    'Physical links and overlap lengths are GFA assertions. Reciprocal records are not independent support. Differing overlap lengths remain explicit.',
    'Neighbor boundary-crossing blocks extend at least 31 bases on each side of the neighbor overlap boundary. These weaker mapping extents can remain inside overlap on the seed and are not equivalent to two exclusive flanks or phasing distant markers.',
    'Reads are the complete imported subset, not newly recruited genome-wide. The original conflicting cohort remains labeled separately.',
    'Read mapping competes only among the seed and immediate neighbors. Contig mapping uses the two selected contig controls only. MAPQ and best scores are conditional on those restricted targets.',
    'Exact 31-base and 500-base anchors are sampled, not an exhaustive search. All unique-within-read exact anchor matches retain minimum quality, including low-quality matches; paired spanning anchors separately require Q20. Counts are independent within each complete source, on both strands; representation uniqueness is not unique biological origin.',
    'Spanning requires ordered exact anchors outside the declared overlap on both segments, with expected spacing within 100 bp. It is stronger than mapping within shared overlap, but does not establish a unique chromosome or validate a scaffold join.',
    'Where simple overlap declarations disagree, extension intervals use their largest value conservatively. Unsupported CIGARs and self links have no inferred extension geometry.',
    'Anchors with repeated exact matches in one read are omitted rather than assigned to one occurrence. Absence of sampled matches is not absence of spanning molecules.',
    'Local base correspondence follows a unique consistent reported CIGAR projection; deletions and conflicting projections are unresolved. MAFFT is a display alignment, not an origin assignment.',
]


def _echo(args):
    return dict(requested_sites=args['sites'], requested_selections=args['selections'], requested_comparison_contig=args['comparison_contig'], requested_flank_bases=args.get('flank_bases',20000), requested_cohort_flank_bases=args.get('cohort_flank_bases',20000), seed_unitig=args['seed_unitig'], requested_seed_unitig=args['seed_unitig'])


def _snapshot(project,binding,meta):
    with closing(sqlite3.connect(read_support._path(project,binding).as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('BEGIN')
        current=json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
        if current['id']!=meta['id'] or current['reads_sha256']!=meta['reads_sha256']:fail('revision_conflict','Imported reads changed')
        if db.execute('SELECT count(*) FROM reads').fetchone()[0]>MAX_READS:fail('limit_exceeded','Neighbor inspection supports at most 500 imported reads')
        return {name:(seq,quality) for name,seq,quality in db.execute('SELECT name,sequence,quality FROM reads ORDER BY name')}


def _geometry(connection,seed,sequences):
    ends=connection['endpoints'];info=[r['overlap_info'] for r in connection['records']]
    if connection['self_link'] or any(i['kind']!='simple_M' for i in info):return None
    a=next(e for e in ends if e['segment']==seed);b=next(e for e in ends if e['segment']!=seed)
    n=max(i['bases'] for i in info)
    if n+K>min(len(sequences[a['segment']]),len(sequences[b['segment']])):return None
    # Traverse seed toward its linked end, then neighbor away from its linked end.
    sa='+' if a['side']=='R' else '-';sb='+' if b['side']=='L' else '-'
    aa=sequences[a['segment']] if sa=='+' else rc(sequences[a['segment']])
    bb=sequences[b['segment']] if sb=='+' else rc(sequences[b['segment']])
    return dict(seed_segment=seed,neighbor_segment=b['segment'],seed_orientation=sa,neighbor_orientation=sb,overlap_bases=n,overlap_min=min(i['bases'] for i in info),overlap_max=n,seed_word=aa[len(aa)-n-K:len(aa)-n],neighbor_word=bb[n:n+K],neighbor_start=n if sb=='+' else 0,neighbor_end=len(bb) if sb=='+' else len(bb)-n,seed_anchor_interval=dict(start=len(aa)-n-K if sa=='+' else n,end=len(aa)-n if sa=='+' else n+K,orientation=sa),neighbor_anchor_interval=dict(start=n if sb=='+' else len(bb)-n-K,end=n+K if sb=='+' else len(bb)-n,orientation=sb))


def _hits(word,sequence,quality=None,minimum_quality=20):
    hits=[]
    length=len(word)
    if not length or set(word)-set('ACGT'):return hits
    for direction,probe in (('+',word),('-',rc(word))):
        pos=sequence.find(probe)
        while pos>=0:
            q=min(ord(c)-33 for c in quality[pos:pos+length]) if quality is not None else None
            if quality is None or q>=minimum_quality:hits.append(dict(start=pos,end=pos+length,orientation=direction,minimum_quality=q,q20=q is not None and q>=20))
            if len(hits)>256:return []  # Repetitive anchors are deliberately unusable.
            pos=sequence.find(probe,pos+1)
    return hits


def _span_reads(geometry,raw,cohort):
    if geometry is None:return []
    result=[]
    for name,(seq,qual) in raw.items():
        left=_hits(geometry['seed_word'],seq,qual,minimum_quality=0);right=_hits(geometry['neighbor_word'],seq,qual,minimum_quality=0)
        if len(left)!=1 or len(right)!=1 or left[0]['orientation']!=right[0]['orientation']:continue
        a,b=left[0],right[0]
        if a['minimum_quality']<20 or b['minimum_quality']<20:continue
        distance=(b['start']-a['start'])*(1 if a['orientation']=='+' else -1)
        error=distance-(geometry['overlap_bases']+K)
        if distance>=K and abs(error)<=100:
            result.append(dict(name=name,in_conflicting_group=name in cohort,orientation=a['orientation'],seed_anchor=a,neighbor_anchor=b,spacing_error=error,status='ordered_exact_flanks'))
    return result


def _anchors(connections,sequences,raw):
    result=[];seen=set()
    for c in connections:
        g=c.get('geometry')
        if not g:continue
        segment=g['neighbor_segment'];lo,hi=g['neighbor_start'],g['neighbor_end']
        samples=[(p,K) for p in sorted({lo,min(hi-K,lo+1000),max(lo,hi-K-1000),hi-K}) if lo<=p and p+K<=hi]
        samples.extend((p,500) for p in range(((lo+499)//500)*500,hi-499,500))
        for p,length in samples:
            if (segment,p,length) in seen:continue
            seen.add((segment,p,length));word=sequences[segment][p:p+length]
            if set(word)-set('ACGT'):continue
            if len(result)>=MAX_ANCHORS:fail('limit_exceeded','More than 256 sampled neighbor anchors; choose a smaller neighborhood')
            result.append(dict(id=hashlib.sha256((segment+':'+str(p)+':'+word).encode()).hexdigest()[:20],segment=segment,start=p,end=p+length,sequence=word,source_occurrences={'contig':0,'unitig':0},counts_complete=False,reads=[dict(name=name,**hits[0]) for name,(seq,q) in raw.items() if len(hits:=_hits(word,seq,q,minimum_quality=0))==1]))
    return result


def _scan(project,sources,anchors):
    stats=dict(complete=True,segments_scanned=0,bases_scanned=0,missing_sequences=0,source_counts={})
    deadline=time.monotonic()+MAX_SCAN_SECONDS
    try:import ahocorasick
    except ImportError:fail('dependency_unavailable','Install pyahocorasick for bounded whole-source anchor counting')
    words={}
    for index,a in enumerate(anchors):
        for word in {a['sequence'],rc(a['sequence'])}:words.setdefault(word,[]).append(index)
    automaton=ahocorasick.Automaton()
    for word,indices in words.items():automaton.add_word(word,indices)
    if words:automaton.make_automaton()
    stats['method']='Aho-Corasick exact overlapping matches; separate per-source occurrence counts'
    for label,source in zip(('contig','unitig'),sources):
        count=dict(complete=True,segments_scanned=0,bases_scanned=0,missing_sequences=0)
        for _,length,seq,_ in read_copies._segments(project,source):
            if time.monotonic()>deadline or stats['bases_scanned']+(length or 0)>MAX_SCAN_BASES:
                count['complete']=False;break
            count['segments_scanned']+=1;stats['segments_scanned']+=1
            if seq is None:count['missing_sequences']+=1;stats['missing_sequences']+=1;count['complete']=False;continue
            count['bases_scanned']+=len(seq);stats['bases_scanned']+=len(seq)
            if words:
                for matched,(_,indices) in enumerate(automaton.iter(seq)):
                    for i in indices:anchors[i]['source_occurrences'][label]+=1
                    if matched%4096==0 and time.monotonic()>deadline:
                        count['complete']=False;break
                if not count['complete']:break
        stats['source_counts'][label]=count;stats['complete'] &= count['complete']
    for a in anchors:a['counts_complete']=stats['complete']
    return stats


def _map_contigs(sequences,controls):
    executable=shutil.which('minimap2')
    if not executable:fail('aligner_unavailable','Install minimap2 for neighbor placements')
    result={name:[] for name in sequences};names=list(sequences);targets=list(controls)
    with tempfile.TemporaryDirectory(prefix='panspy-neighbor-contigs-') as temp:
        folder=Path(temp);target=folder/'targets.fa';query=folder/'query.fa'
        target.write_text(''.join('>row_'+str(i)+'\n'+controls[n]+'\n' for i,n in enumerate(targets)))
        query.write_text(''.join('>row_'+str(i)+'\n'+sequences[n]+'\n' for i,n in enumerate(names)))
        paf,_=dotplot._run([executable,'-x','asm5','-c','--eqx','--secondary=yes','-N','100','-p','0','-t','1',str(target),str(query)],folder/'out.paf',folder/'err',time.monotonic()+30,4_000_000)
        if len(paf.splitlines())>10000:fail('limit_exceeded','Too many neighbor mapping blocks')
        for line in paf.splitlines():
            f=line.split('\t')
            try:
                i=int(f[0].removeprefix('row_'));j=int(f[5].removeprefix('row_'))
                if f[0]!='row_'+str(i) or f[5]!='row_'+str(j) or not 0<=i<len(names) or not 0<=j<len(targets):raise ValueError()
            except (ValueError,IndexError):fail('alignment_failed','Invalid mapper identifiers')
            block=dotplot._parse(line,dict(index=i,start=0,end=len(sequences[names[i]])),dict(index=j,start=0,end=len(controls[targets[j]])))[0]
            result[names[i]].append(dict(contig=targets[j],**block))
    return result


def query(project,args):
    seed=read_support._text(args['seed_unitig'],'seed unitig',256)
    clean={k:v for k,v in args.items() if k!='seed_unitig'}
    binding,sources,_,meta,base_key=read_copies._validated(project,clean)
    key=hashlib.sha256(json.dumps([VERSION,base_key,seed]).encode()).hexdigest()
    directory=project.directory/'unitig-neighbor-cache';cache=directory/(key+'.json')
    if cache.exists():result=json.loads(cache.read_text());result['cache_hit']=True;return result
    copies=read_copies.query(project,clean)
    if not any(c['source_id']==sources[1]['id'] and c['segment']==seed for c in copies['candidates']):fail('invalid_argument','Choose a unitig candidate from the source-bound copy search')
    raw=_snapshot(project,binding,meta);cohort={r['name'] for r in copies['reads']}
    utg=sources[1]
    topology=overlaps.query(utg,[seed],limit=MAX_NEIGHBORS,graph=None if project._index_metadata(utg) else project._graph(utg),index_path=project._index_path(utg) if project._index_metadata(utg) else None)
    if topology['truncated']:fail('limit_exceeded','Seed adjacency exceeds neighbor inspection budget')
    names=list(dict.fromkeys([seed]+[e['segment'] for c in topology['connections'] for e in c['endpoints']]))
    def fetch(source,name):
        n,available,_=unitig_intervals._node(project,source,name)
        if not available or n is None:fail('sequence_unavailable','Stored sequence required',segment=name)
        if n>MAX_SEQUENCE:fail('limit_exceeded','Neighbor inspection sequence exceeds 2 Mb',segment=name)
        return unitig_intervals._node(project,source,name,True)[2]
    sequences={n:fetch(utg,n) for n in names};controls={n:fetch(sources[0],n) for n in dict.fromkeys([copies['primary_segment'],args['comparison_contig']])}
    if sum(map(len,sequences.values()))+sum(map(len,controls.values()))>MAX_SELECTED_BASES:fail('limit_exceeded','Neighbor inspection exceeds 8 Mb')
    connections=topology['connections']
    for c in connections:
        c['geometry']=_geometry(c,seed,sequences);c['spanning_reads']=_span_reads(c['geometry'],raw,cohort)
        # Sequence strings are method details, not duplicate user-visible data.
        if c['geometry']:
            c['geometry'].pop('seed_word');c['geometry'].pop('neighbor_word')
    anchors=_anchors(connections,sequences,raw);scan=_scan(project,sources,anchors)
    targets=[dict(id=n,segment=n,source_id=utg['id'],source_revision=utg['revision'],node_length=len(s),orientation='+',flank_start=0,flank_end=len(s),_window=s,read_evidence=[]) for n,s in sequences.items()]
    summaries=[dict(name=n) for n in raw];mapping=read_copies._map_reads(targets,raw,summaries)
    mapping['scope']='Complete seed and immediate-neighbor sequences only; not a whole-unitig-source mapping competition.'
    contig_blocks=_map_contigs(sequences,controls)
    segments=[dict(segment=c['segment'],length=c['node_length'],role='seed' if c['segment']==seed else 'neighbor',contig_blocks=contig_blocks[c['segment']],read_alignments=[dict(name=e['name'],in_conflicting_group=e['name'] in cohort,**b) for e in c['read_evidence'] for b in e['alignments']]) for c in targets]
    for connection in connections:
        g=connection.get('geometry');connection['neighbor_boundary_reads']=[]
        if g:
            boundary=g['neighbor_start'] if g['neighbor_orientation']=='+' else g['neighbor_end']
            neighbor=next(s for s in segments if s['segment']==g['neighbor_segment'])
            qualifying={}
            for block in neighbor['read_alignments']:
                if block['target_start']<=boundary-K and block['target_end']>=boundary+K:qualifying.setdefault(block['name'],[]).append(block)
            connection['neighbor_boundary_reads']=[dict(max(blocks,key=lambda b:b.get('alignment_score',0)),boundary=boundary,matching_block_count=len(blocks),status='reported_alignment_crosses_overlap_boundary') for blocks in qualifying.values()]
    result=dict(**binding,**_echo(args),status='ready' if scan['complete'] and mapping['status']=='ready' else 'partial',cache_hit=False,reads_sha256=meta['reads_sha256'],readset_id=meta['id'],read_count=len(raw),read_scope=meta['scope'],readset=dict(count=len(raw),scope=meta['scope']),conflicting_read_names=sorted(cohort),segments=segments,connections=connections,anchors=anchors,scan=scan,contig_lengths={n:len(s) for n,s in controls.items()},read_mapping=mapping,contig_mapping_scope='Two selected contig controls only; query=unitig, target=contig. Not a whole-primary-source competition.',limitations=LIMITATIONS)
    # Recheck identities before publishing or returning potentially long computations.
    read_copies._validated(project,clean);_snapshot(project,binding,meta)
    if result['status']=='ready':
        directory.mkdir(parents=True,exist_ok=True)
        with tempfile.NamedTemporaryFile('w',dir=directory,delete=False) as handle:json.dump(result,handle);temporary=handle.name
        os.replace(temporary,cache)
    return result


def _contig_projection(blocks,position):
    values=set()
    for b in blocks:
        if not b['query_start']<=position<b['query_end']:continue
        q=b['query_start'] if b['strand']=='+' else b['query_end']-1;t=b['target_start'];step=1 if b['strand']=='+' else -1
        for size,op in re.findall(r'(\d+)([MID=X])',b.get('cigar') or ''):
            size=int(size)
            if op in 'M=X':
                offset=(position-q)*step
                if 0<=offset<size:values.add((t+offset,b['strand']))
                q+=step*size;t+=size
            elif op=='I':
                if 0<=(position-q)*step<size:values.add((None,b['strand']))
                q+=step*size
            elif op=='D':t+=size
    return next(iter(values)) if len(values)==1 and next(iter(values))[0] is not None else None


def alignment(project,args):
    segment=read_support._text(args['segment'],'segment',256);name=read_support._text(args['read_name'],'read name',512)
    position=args['position'];padding=args.get('padding',50)
    if type(position) is not int or position<0 or type(padding) is not int or padding not in (50,100,250):fail('invalid_argument','Invalid position or padding')
    clean={k:v for k,v in args.items() if k not in ('segment','read_name','position','padding')}
    result=query(project,clean);entry=next((s for s in result['segments'] if s['segment']==segment),None)
    if entry is None or position>=entry['length']:fail('invalid_argument','Position is outside returned neighbor sequence')
    binding,sources,_,meta,_=read_copies._validated(project,{k:v for k,v in clean.items() if k!='seed_unitig'})
    raw=read_copies._read_snapshot(project,binding,meta,[name]).get(name)
    if raw is None:fail('not_found','Read is absent from imported subset')
    candidate=dict(orientation='+',node_length=entry['length'],read_evidence=[dict(name=name,alignments=[b for b in entry['read_alignments'] if b['name']==name])])
    localization=read_copies._project_read_site(candidate,name,position)
    rows=[];missing=[]
    def append(role,source,seg,p,direction,seq,quality=None):
        oriented=p if direction=='+' else len(seq)-1-p
        rows.append(read_marker_alignment._window(dict(role=role,segment=seg,orientation=direction,**({} if source is None else dict(source_id=source['id'],source_revision=source['revision']))),seq,max(0,oriented-padding),min(len(seq),oriented+padding+1),(p,p+1),quality))
    seq=unitig_intervals._node(project,sources[1],segment,True)[2];append('unitig',sources[1],segment,position,'+',seq)
    for i,contig in enumerate(result['contig_lengths']):
        p=_contig_projection([b for b in entry['contig_blocks'] if b['contig']==contig],position)
        if p:
            seq=unitig_intervals._node(project,sources[0],contig,True)[2];append('contig' if i==0 else 'comparison',sources[0],contig,p[0],p[1],seq)
        else:missing.append(dict(role='contig' if i==0 else 'comparison',segment=contig,message='No unique consistent reported alignment projection'))
    if localization:append('read',None,name,localization['position'],localization['orientation'],raw[0],raw[1])
    else:missing.append(dict(role='read',segment=name,message='No unique consistent reported alignment projection'))
    out=dict(**binding,**_echo(clean),status='ready' if not missing else 'partial',reads_sha256=meta['reads_sha256'],readset_id=meta['id'],requested_segment=segment,requested_position=position,requested_read_name=name,requested_padding=padding,rows=rows,missing_rows=missing,read_localization=localization,limitations=LIMITATIONS,alignment=dict(status='alignment_unavailable',columns=None,aligner_version=None))
    try:aligned,version=sequence_view._mafft([r['sequence'] for r in rows])
    except DomainError as error:out['alignment'].update(message=error.message,error_code=error.code)
    else:
        read_marker_alignment.annotate(rows,aligned);out['alignment'].update(status='aligned',columns=len(aligned[0]),aligner_version=version)
    return out
