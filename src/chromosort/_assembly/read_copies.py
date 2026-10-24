"""Exact signature nomination and bounded candidate-flank evidence.

Candidate representations are not independent biological copies. Matches are
conditional on this search and imported read subset, never origin assignments.
"""
from collections import Counter, defaultdict
from contextlib import closing
import hashlib
import json
import os
import shutil
import re
from pathlib import Path
import sqlite3
import tempfile
import time

from . import dotplot, indexed, read_support, read_marker_alignment, sequence_view, unitig_intervals
from .gfa import DomainError, fail, reverse_complement

VERSION = 4
MAX_BASES = 6_000_000_000
MAX_SEGMENT = 64_000_000
MAX_CANDIDATES = 32
MAX_WINDOW_BASES = 1_000_000
MAX_OCCURRENCES = 256
MAX_SECONDS = 90
MAX_GROUP = 40
K = 31
LIMITATIONS = [
    'Nomination searches exact 31-base site contexts in the explicitly bound contig and unitig sources, on both strands, with ordered site spacing within 300 bp. It is not exhaustive homology discovery; divergent or missing sequences can be missed.',
    'Contigs and unitigs are different assembly representations and may describe the same biological copy. Candidate counts are not copy number.',
    'The read group is recomputed from the original pairwise conflicting-flank classification across the imported subset. Reads were not newly recruited genome-wide.',
    'Outer-flank support uses Q20 exact nonoverlapping 31-base matches outside the entire two-site interval, unique within the oriented read and candidate window, with site-relative offsets within 100 bp.',
    'Distinguishing words occur in one returned candidate window only, counting reverse complements. This is candidate-window uniqueness, not genome-wide uniqueness; an incomplete search disables distinguishing labels.',
    'Compatible or tied candidates remain hypotheses. Missing matches, read errors, short reads, repeated sequence and missing copies prevent unique-origin conclusions.',
    'Native coordinates are zero-based half-open. Display orientation follows the primary contig native forward strand. MAFFT is a display alignment, not an error diagnosis.',
]
BASE_KEYS = ('source_id','unitig_source_id','expected_source_revision','expected_unitig_source_revision','expected_context_revision','expected_unitig_context_revision','selections','comparison_contig','flank_bases')


def _positions(sequence, word):
    values=[]; at=sequence.find(word)
    while at >= 0 and len(values) <= MAX_OCCURRENCES:
        values.append(at); at=sequence.find(word,at+1)
    return values


def pairs(sequence, words, distance, variants=False):
    """Retain every bounded ordered occurrence; coordinates are oriented centers."""
    out=[]; limited=False
    for orientation in ('+','-'):
        # Search reverse words in the native string; do not duplicate a huge segment.
        locations=[]
        for word in words:
            probes = [word[:15]+base+word[16:] for base in 'ACGT'] if variants else [word]
            hits=set()
            for probe in probes:
                motif=probe if orientation=='+' else reverse_complement(probe)
                found=_positions(sequence,motif)
                if len(found)>MAX_OCCURRENCES: limited=True
                for at in found[:MAX_OCCURRENCES]:
                    hits.add(at+15 if orientation=='+' else len(sequence)-at-16)
            locations.append(sorted(hits))
        for left in locations[0]:
            for right in locations[1]:
                if right>left and abs((right-left)-distance)<=300:
                    out.append((orientation,left,right))
                    if len(out)>MAX_OCCURRENCES:
                        return out[:MAX_OCCURRENCES],True
    return out,limited


def _segments(project, source):
    if project._index_metadata(source):
        with indexed.connect(project._index_path(source)) as db:
            # Check length before fetching potentially huge sequence values.
            for row in db.execute('SELECT name,length,sequence IS NOT NULL AS available FROM segments ORDER BY n'):
                if not row['available'] or row['length'] is None or row['length']>MAX_SEGMENT:
                    yield row['name'],row['length'],None,bool(row['available'])
                else:
                    seq=db.execute('SELECT sequence FROM segments WHERE name=?',(row['name'],)).fetchone()[0]
                    yield row['name'],row['length'],seq,True
    else:
        for name,row in sorted(project._graph(source)['segments'].items()):
            yield name,row['length'],row['sequence'] if (row['length'] or 0)<=MAX_SEGMENT else None,row['sequence'] is not None


def _candidate(source,name,sequence,orientation,a,b,kind,span):
    n=len(sequence)
    start,end=(a-15,b+16) if orientation=='+' else (n-b-16,n-a+15)
    fs,fe=max(0,a-15-span),min(n,b+16+span)
    ns,ne=(fs,fe) if orientation=='+' else (n-fe,n-fs)
    window=sequence[ns:ne]
    if orientation=='-': window=reverse_complement(window)
    native=[a,b] if orientation=='+' else [n-a-1,n-b-1]
    key=[source['id'],source['revision'],name,orientation,*native]
    return dict(id=hashlib.sha256(json.dumps(key).encode()).hexdigest()[:24],source_id=source['id'],source_revision=source['revision'],segment=name,orientation=orientation,node_length=n,start=start,end=end,site_positions=native,site_bases=[window[a-fs],window[b-fs]],kind=kind,flank_start=ns,flank_end=ne,flank_sequence_sha256=hashlib.sha256(window.encode()).hexdigest(),read_evidence=[],_window=window,_offset=fs,_sites=[a,b])


def _validated(project,args):
    binding,_,sources=read_support._binding(project,args)
    digest=args['expected_reads_sha256']
    if not isinstance(digest,str) or len(digest)!=64 or any(c not in '0123456789abcdef' for c in digest):
        fail('invalid_argument','Expected read checksum must be SHA256')
    sites=args['sites']
    if not isinstance(sites,list) or len(sites)!=2 or any(not isinstance(s,dict) or set(s)!= {'position','base'} or type(s['position']) is not int or s['position']<15 or s['base'] not in ('A','C','G','T') for s in sites):
        fail('invalid_argument','Choose two native primary-contig sites with A/C/G/T bases and 15 bases on each side')
    if not 31 <= sites[1]['position']-sites[0]['position'] <= 100000:
        fail('invalid_argument','Sites must increase and be 31–100000 bases apart')
    span=args.get('flank_bases',20000)
    if type(span) is not int or span not in (5000,20000): fail('invalid_argument','Invalid flank span')
    cohort_span=args.get('cohort_flank_bases',20000)
    if type(cohort_span) is not int or cohort_span not in (5000,20000): fail('invalid_argument','Invalid cohort flank span')
    # Validate sequence selection schema and immutable source/sequence scope through the existing API.
    clean={k:args[k] for k in BASE_KEYS if k in args}
    path=read_support._path(project,binding)
    if not path.exists(): fail('evidence_unavailable','Import source-bound reads first')
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db:
        meta=json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
    if meta['binding']!=binding or meta['reads_sha256']!=digest: fail('revision_conflict','Imported reads or source binding changed')
    key=hashlib.sha256(json.dumps(dict(version=VERSION,binding=binding,request=clean,cohort_flank_bases=cohort_span,sites=sites,reads=digest,readset_id=meta['id']),sort_keys=True).encode()).hexdigest()
    return binding,sources,clean,meta,key


def _read_snapshot(project,binding,meta,names):
    with closing(sqlite3.connect(read_support._path(project,binding).as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('BEGIN')
        current=json.loads(db.execute('SELECT value FROM meta').fetchone()[0])
        if current['id']!=meta['id'] or current['reads_sha256']!=meta['reads_sha256']: fail('revision_conflict','Imported reads changed during copy inspection')
        return {name:db.execute('SELECT sequence,quality FROM reads WHERE name=?',(name,)).fetchone() for name in names}


def _flanks(candidates, reads, words, distance, complete):
    # Every word is checked on both strands in all returned windows. This is
    # deliberately more conservative than treating matching CTG/UTG copies independently.
    ownership=defaultdict(set); occurrences=[]
    for i,c in enumerate(candidates):
        seq=c['_window']; counts=Counter(min(seq[p:p+K],reverse_complement(seq[p:p+K])) for p in range(len(seq)-K+1) if set(seq[p:p+K])<=set('ACGT'))
        occurrences.append(counts)
        for word in counts: ownership[word].add(i)
    summaries=[]
    for name,(raw,quality) in reads.items():
        locations,limited=pairs(raw,words,distance)
        if len(locations)!=1 or limited:
            summaries.append(dict(name=name,status='unresolved_signature',compatible_candidate_ids=[],site_positions=None,orientation=None));continue
        direction,ra,rb=locations[0]
        seq=raw if direction=='+' else reverse_complement(raw)
        quals=quality if direction=='+' else quality[::-1]
        seen=defaultdict(list)
        for p in range(len(seq)-K+1): seen[seq[p:p+K]].append(p)
        compatible=[]
        for i,c in enumerate(candidates):
            win=c['_window']; a,b=c['_sites']; offset=c['_offset']
            matches=[]
            for lo,hi,side,refedge,readedge in ((0,a-15-offset,'left',a,ra),(b+16-offset,len(win),'right',b,rb)):
                last_ref=last_read=-K
                for p in range(lo,hi-K+1):
                    word=win[p:p+K]; canonical=min(word,reverse_complement(word))
                    at=seen.get(word,[])
                    if len(at)!=1 or occurrences[i][canonical]!=1:continue
                    j=at[0]
                    if p<last_ref+K or j<last_read+K or (side=='left' and j+K>ra-15) or (side=='right' and j<rb+16):continue
                    error=(j-readedge)-(p+offset-refedge)
                    if abs(error)>100 or min(ord(q)-33 for q in quals[j:j+K])<20:continue
                    distinguishing=complete and len(ownership[canonical])==1
                    nr=p+offset if c['orientation']=='+' else c['node_length']-p-offset-K
                    nq=j if direction=='+' else len(raw)-j-K
                    matches.append(dict(reference_start=nr,reference_end=nr+K,read_start=nq,read_end=nq+K,side=side,minimum_quality=min(ord(q)-33 for q in quals[j:j+K]),offset_error=error,distinguishing=distinguishing))
                    last_ref,last_read=p,j
            counts={side:sum(m['side']==side for m in matches) for side in ('left','right')}
            distinct={side:sum(m['side']==side and m['distinguishing'] for m in matches) for side in ('left','right')}
            supported=all(counts.values())
            if supported: compatible.append(c['id'])
            # Display bounded markers while retaining full nonoverlapping counts.
            shown=[]
            for side in ('left','right'): shown.extend([m for m in matches if m['side']==side][:8])
            c['read_evidence'].append(dict(name=name,orientation=direction,left_matches=counts['left'],right_matches=counts['right'],distinguishing_left=distinct['left'],distinguishing_right=distinct['right'],markers=shown,omitted_markers=len(matches)-len(shown),status='both_flanks' if supported else 'one_flank' if matches else 'no_outer_flank_match'))
        summaries.append(dict(name=name,orientation=direction,site_positions=[ra,rb] if direction=='+' else [len(raw)-ra-1,len(raw)-rb-1],compatible_candidate_ids=compatible,status='tied' if len(compatible)>1 else 'compatible' if compatible else 'unresolved'))
    return summaries


def _map_reads(candidates, raw, summaries):
    """Map unchanged complete reads competitively to returned oriented windows."""
    scope='Returned candidate windows and original contig controls only; not a whole-genome mapping competition.'
    result=dict(status='unavailable',method='minimap2_map_hifi',scope=scope,aligner_version=None,
                limits=dict(seconds=20,output_bytes=4_000_000,max_secondary=100),
                limitations=['Best means greatest single reported alignment AS score; split blocks are retained separately, never summed. Ties remain explicit.',
                             'These candidate windows omit unknown copies and portions outside the requested flank span. MAPQ is conditional on this restricted target pool and does not establish unique origin.',
                             'Full-read alignment uses all read bases, including the signature sites. It is not independent outer-flank confirmation and is not quality-weighted.'])
    for c in candidates:
        existing={e['name']:e for e in c['read_evidence']}
        for name in raw:
            if name not in existing:
                c['read_evidence'].append(dict(name=name,orientation=None,left_matches=0,right_matches=0,distinguishing_left=0,distinguishing_right=0,markers=[],omitted_markers=0,status='unresolved_signature'))
        for e in c['read_evidence']:e['alignments']=[]
    for r in summaries:r.update(best_alignment_candidate_ids=[],best_alignment_score=None)
    executable=shutil.which('minimap2')
    if not executable:
        result['message']='Install minimap2 for full-read candidate comparison; exact flank evidence remains available.';return result
    if not candidates or not raw:
        result.update(status='ready',message='No candidates or conflicting reads to align.');return result
    names=list(raw)
    try:
        with tempfile.TemporaryDirectory(prefix='panspy-read-copies-') as temp:
            folder=Path(temp);target=folder/'targets.fa';query=folder/'reads.fastq'
            target.write_text(''.join('>row_'+str(i)+'\n'+c['_window']+'\n' for i,c in enumerate(candidates)))
            query.write_text(''.join('@read_'+str(i)+'\n'+raw[name][0]+'\n+\n'+raw[name][1]+'\n' for i,name in enumerate(names)))
            output,_=dotplot._run([executable,'-x','map-hifi','-c','--eqx','--secondary=yes','-N','100','-p','0','-t','1',str(target),str(query)],folder/'out.paf',folder/'err.txt',time.monotonic()+20,4_000_000)
            if len(output.splitlines())>10000:fail('limit_exceeded','More than 10000 candidate alignment blocks')
            for line in output.splitlines():
                fields=line.split('\t')
                try:
                    qi=int(fields[0].removeprefix('read_'));ti=int(fields[5].removeprefix('row_'))
                    if fields[0]!='read_'+str(qi) or fields[5]!='row_'+str(ti) or not 0<=qi<len(names) or not 0<=ti<len(candidates):raise ValueError()
                    tags={f[:2]:f[5:] for f in fields[12:] if len(f)>5 and f[2:5] in (':i:',':A:')}
                    score=int(tags['AS']);nm=int(tags['NM'])
                    if nm<0:raise ValueError()
                except (ValueError,KeyError,IndexError):fail('alignment_failed','Invalid candidate mapper identifiers or scores')
                c=candidates[ti];name=names[qi]
                # Reuse strict coordinate/CIGAR parsing after assigning tool-safe row IDs.
                fields[0]='row_'+str(qi)
                block=dotplot._parse('\t'.join(fields),dict(index=qi,start=0,end=len(raw[name][0])),dict(index=ti,start=0,end=len(c['_window'])))[0]
                a,b=block.pop('target_start'),block.pop('target_end')
                ts,te=(c['flank_start']+a,c['flank_start']+b) if c['orientation']=='+' else (c['flank_end']-b,c['flank_end']-a)
                strand=block['strand'] if c['orientation']=='+' else ('-' if block['strand']=='+' else '+')
                block.update(target_start=ts,target_end=te,strand=strand,alignment_score=score,edit_distance=nm,reported_type=tags.get('tp'),read_start=block.pop('query_start'),read_end=block.pop('query_end'))
                next(e for e in c['read_evidence'] if e['name']==name)['alignments'].append(block)
    except DomainError as error:
        for c in candidates:
            for e in c['read_evidence']:e['alignments']=[]
        result.update(message=error.message,error_code=error.code);return result
    for read in summaries:
        scores={c['id']:max((b['alignment_score'] for e in c['read_evidence'] if e['name']==read['name'] for b in e['alignments']),default=None) for c in candidates}
        best=max((v for v in scores.values() if v is not None),default=None)
        read.update(best_alignment_score=best,best_alignment_candidate_ids=[key for key,value in scores.items() if best is not None and value==best])
    result.update(status='ready',aligner_version=sequence_view._version(executable))
    return result


def query(project,args):
    binding,sources,clean,meta,key=_validated(project,args)
    directory=project.directory/'read-copy-cache'; path=directory/(key+'.json')
    if path.exists():
        result=json.loads(path.read_text());result['cache_hit']=True;return result
    evidence=read_support.query(project,{**clean,'flank_bases':args.get('cohort_flank_bases',20000),'align':False,'flank_filter':'conflicting','display_limit':40})
    if evidence['status']!='ready' or (evidence.get('flank_analysis') or {}).get('status')!='ready': fail('evidence_unavailable','Cannot recompute conflicting-read group')
    if evidence['readset']['id']!=meta['id'] or evidence['readset']['reads_sha256']!=args['expected_reads_sha256']: fail('revision_conflict','Read import changed')
    if evidence['remaining_reads'] or evidence['matching_reads']>MAX_GROUP: fail('limit_exceeded','Copy analysis supports at most 40 conflicting reads; no truncated read group is analyzed')
    primary=evidence['hypotheses']['rows'][0]
    full=unitig_intervals._node(project,sources[0],primary['segment'],True)[2]
    sites=args['sites']; words=[]
    for site in sites:
        p=site['position']
        if p+15>=len(full):fail('invalid_argument','Site exceeds primary contig sequence')
        word=full[p-15:p]+site['base']+full[p+1:p+16]
        if not set(word)<=set('ACGT'):fail('invalid_argument','Site contexts must contain only A/C/G/T')
        words.append(word)
    distance=sites[1]['position']-sites[0]['position'];span=args.get('flank_bases',20000)
    scan=dict(segments_scanned=0,bases_scanned=0,missing_sequences=0,oversized_segments=0,occurrences_limited=0,candidates_omitted=0,candidate_window_bases=0,complete=True,limits=dict(max_bases=MAX_BASES,max_segment_bases=MAX_SEGMENT,max_candidates=MAX_CANDIDATES,max_candidate_window_bases=MAX_WINDOW_BASES,max_seconds=MAX_SECONDS,max_occurrences_per_segment=MAX_OCCURRENCES))
    candidates=[];deadline=time.monotonic()+MAX_SECONDS
    control_names={primary['segment'],args['comparison_contig']}
    # Controls first so the candidate cap never suppresses the two requested baselines.
    for name in sorted(control_names):
        seq=unitig_intervals._node(project,sources[0],name,True)[2]
        found,limited=pairs(seq,words,distance,variants=True)
        if limited:scan['occurrences_limited']+=1;scan['complete']=False
        for orientation,a,b in found:
            candidate=_candidate(sources[0],name,seq,orientation,a,b,'control',span)
            if len(candidates)<MAX_CANDIDATES and scan['candidate_window_bases']+len(candidate['_window'])<=MAX_WINDOW_BASES:
                candidates.append(candidate);scan['candidate_window_bases']+=len(candidate['_window'])
            else:scan['candidates_omitted']+=1;scan['complete']=False
    identities={c['id'] for c in candidates}
    stopped=False
    for source in sources:
        for name,length,seq,available in _segments(project,source):
            if time.monotonic()>deadline or scan['bases_scanned']+(length or 0)>MAX_BASES:
                scan['complete']=False;stopped=True;break
            scan['segments_scanned']+=1
            if seq is None:
                scan['oversized_segments' if available else 'missing_sequences']+=1;scan['complete']=False;continue
            scan['bases_scanned']+=len(seq)
            found,limited=pairs(seq,words,distance)
            if limited:scan['occurrences_limited']+=1;scan['complete']=False
            for orientation,a,b in found:
                candidate=_candidate(source,name,seq,orientation,a,b,'signature',span)
                if candidate['id'] in identities:
                    next(c for c in candidates if c['id']==candidate['id'])['kind']='signature_control';continue
                if len(candidates)>=MAX_CANDIDATES or scan['candidate_window_bases']+len(candidate['_window'])>MAX_WINDOW_BASES:
                    scan['candidates_omitted']+=1;scan['complete']=False;continue
                identities.add(candidate['id']);candidates.append(candidate);scan['candidate_window_bases']+=len(candidate['_window'])
        if stopped:break
    names=[r['name'] for r in evidence['read_rows']]
    raw=_read_snapshot(project,binding,meta,names)
    if any(v is None for v in raw.values()):fail('revision_conflict','Read disappeared during copy search')
    summaries=_flanks(candidates,raw,words,distance,scan['complete'])
    mapping=_map_reads(candidates,raw,summaries)
    for c in candidates:
        c['signature_matches']=c['site_bases']==[s['base'] for s in sites]
        c['matching_flank_windows']=[x['id'] for x in candidates if x['id']!=c['id'] and x['flank_sequence_sha256']==c['flank_sequence_sha256']]
        for k in ('_window','_offset','_sites'):c.pop(k)
    result=dict(**binding,status='ready' if scan['complete'] else 'partial',cache_hit=False,reads_sha256=meta['reads_sha256'],readset_id=meta['id'],requested_sites=sites,requested_selections=args['selections'],requested_comparison_contig=args['comparison_contig'],requested_flank_bases=span,requested_cohort_flank_bases=args.get('cohort_flank_bases',20000),primary_segment=primary['segment'],scan=scan,candidates=candidates,reads=summaries,conflicting_reads=len(names),signature_words=words,long_read_alignment=mapping,limitations=LIMITATIONS)
    # Cache only complete scans; partial results can be retried. Atomic publication.
    if scan['complete'] and mapping['status']=='ready':
        directory.mkdir(parents=True,exist_ok=True)
        with tempfile.NamedTemporaryFile('w',dir=directory,delete=False) as f:json.dump(result,f);temporary=f.name
        os.replace(temporary,path)
    return result


def _project_read_site(candidate, name, native_site):
    """Unique reported CIGAR correspondence; gaps never invent read bases."""
    positions=set()
    for evidence in candidate['read_evidence']:
        if evidence['name']!=name:continue
        for block in evidence.get('alignments',[]):
            if not block['target_start']<=native_site<block['target_end']:continue
            # CIGAR follows the oriented target used by minimap2, not native minus coordinates.
            forward=candidate['orientation']=='+'
            target=block['target_start'] if forward else candidate['node_length']-block['target_end']
            wanted=native_site if forward else candidate['node_length']-native_site-1
            direction=block['strand'] if forward else ('-' if block['strand']=='+' else '+')
            step=1 if direction=='+' else -1
            query=block['read_start'] if step==1 else block['read_end']-1
            for count,op in re.findall(r'(\d+)([MID=X])',block.get('cigar') or ''):
                count=int(count)
                if op in 'M=X':
                    if target<=wanted<target+count:positions.add((query+step*(wanted-target),direction))
                    target+=count;query+=step*count
                elif op=='I':query+=step*count
                elif op=='D':
                    if target<=wanted<target+count:positions.add((None,direction))
                    target+=count
    if len(positions)==1:
        position,direction=next(iter(positions))
        if position is not None:return dict(method='reported_candidate_cigar',position=position,orientation=direction,qualification='Unique consistent site projection among reported candidate alignments; heuristic mapping can be ambiguous. Read base and quality are fetched from the original FASTQ.')
    return None


def alignment(project,args):
    padding=args.get('padding',50);site=args['site_index'];name=read_support._text(args['read_name'],'read name',512)
    if type(padding) is not int or padding not in (50,100,250) or type(site) is not int or site not in (0,1):fail('invalid_argument','Invalid site index or context padding')
    clean={k:v for k,v in args.items() if k not in ('padding','site_index','read_name','candidate_id')}
    result=query(project,clean)
    selected=next((c for c in result['candidates'] if c['id']==args['candidate_id']),None)
    read=next((r for r in result['reads'] if r['name']==name),None)
    if selected is None or read is None:fail('invalid_argument','Candidate or read is not in recomputed source-bound evidence')
    binding,_,_,meta,_=_validated(project,clean)
    raw=_read_snapshot(project,binding,meta,[name])[name]
    rows=[];missing=[]
    targets=[('contig',result['primary_segment']),('comparison',args['comparison_contig'])]
    for role,segment in targets:
        options=[c for c in result['candidates'] if c['source_id']==args['source_id'] and c['segment']==segment]
        if len(options)!=1:
            missing.append(dict(role=role,segment=segment,message='Control locus missing or repeated under exact-context correspondence'));continue
        c=options[0];source=project._source(c['source_id']);seq=unitig_intervals._node(project,source,c['segment'],True)[2]
        p=c['site_positions'][site];at=p if c['orientation']=='+' else len(seq)-1-p
        rows.append(read_marker_alignment._window(dict(c,role=role),seq,max(0,at-padding),min(len(seq),at+padding+1),(p,p+1)))
    c=selected;source=project._source(c['source_id']);seq=unitig_intervals._node(project,source,c['segment'],True)[2]
    p=c['site_positions'][site];at=p if c['orientation']=='+' else len(seq)-1-p
    rows.append(read_marker_alignment._window(dict(c,role='candidate'),seq,max(0,at-padding),min(len(seq),at+padding+1),(p,p+1)))
    localization=dict(method='exact_two_site_contexts',position=read['site_positions'][site],orientation=read['orientation'],qualification='One ordered pair of exact 31-base site contexts in the original read.') if read['site_positions'] is not None else _project_read_site(selected,name,selected['site_positions'][site])
    if localization is not None:
        p=localization['position'];direction=localization['orientation'];at=p if direction=='+' else len(raw[0])-1-p
        rows.append(read_marker_alignment._window(dict(role='read',segment=name,orientation=direction),raw[0],max(0,at-padding),min(len(raw[0]),at+padding+1),(p,p+1),raw[1]))
    else:missing.append(dict(role='read',segment=name,message='Neither exact site contexts nor one consistent reported CIGAR projection localizes this read base'))
    out=dict(**binding,status='ready' if not missing else 'partial',reads_sha256=meta['reads_sha256'],readset_id=meta['id'],requested_sites=args['sites'],requested_selections=args['selections'],requested_comparison_contig=args['comparison_contig'],requested_flank_bases=args.get('flank_bases',20000),requested_cohort_flank_bases=args.get('cohort_flank_bases',20000),requested_candidate_id=args['candidate_id'],requested_read_name=name,requested_site_index=site,requested_padding=padding,rows=rows,missing_rows=missing,read_localization=localization,limitations=LIMITATIONS,alignment=dict(status='alignment_unavailable',columns=None,aligner_version=None))
    try:aligned,version=sequence_view._mafft([r['sequence'] for r in rows])
    except DomainError as error:out['alignment'].update(message=error.message,error_code=error.code)
    else:
        read_marker_alignment.annotate(rows,aligned)
        out['alignment'].update(status='aligned',columns=len(aligned[0]),aligner_version=version)
    return out
