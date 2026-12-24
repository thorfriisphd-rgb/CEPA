#!/usr/bin/env python3
"""CEPA v0.5 graphical-report module (standalone, offline).

Install in CEPA/scripts/ and run after analysis and table generation.
No analytical scripts or original baseline files are modified.
Uses Python's standard library and native browser JavaScript/SVG.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path
from urllib.parse import quote

FIELDS = ("Core_length", "Identical", "Identity_pct", "Coverage_pct",
          "Insertions", "Deletions")
VERSION = "0.5.0"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
                f"Invalid or duplicate headers: {path}")
        rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows),
            f"Empty or malformed TSV: {path}")
    return rows


def unique(rows, fields, label):
    result = {}
    for row in rows:
        key = tuple(row[f] for f in fields)
        require(key not in result, f"Duplicate {label}: {key}")
        result[key] = row
    return result


def validated_metrics(row, expected_length, label):
    n, identical, insertions, deletions = [int(row[x]) for x in
        ("Core_length", "Identical", "Insertions", "Deletions")]
    identity, coverage = [Decimal(row[x]) for x in ("Identity_pct", "Coverage_pct")]
    require(n == expected_length and n > 0 and 0 <= deletions <= n
            and insertions >= 0 and 0 <= identical <= n - deletions,
            f"Invalid counts in {label}")
    require(identity.is_finite() and coverage.is_finite()
            and 0 <= identity <= coverage <= 100, f"Invalid percentages in {label}")
    # Match CEPA's own rounding; never recalculate a value for plotting.
    require(identity == Decimal(f"{100 * identical / n:.2f}")
            and coverage == Decimal(f"{100 * (n - deletions) / n:.2f}"),
            f"Counts and percentages disagree: {label}")
    return {"length": n, "identical": identical, "insertions": insertions,
            "deletions": deletions, "identity": row["Identity_pct"],
            "coverage": row["Coverage_pct"]}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def assemble(project, output, out):
    config = project / "config"
    tables = output / "tables"
    audit = output / "audit"
    scripts = Path(__file__).resolve().parent
    sources = {}

    def contained(parent, filename):
        parent = parent.resolve()
        path = (parent / filename).resolve()
        require(path.is_relative_to(parent), f"Path escapes directory: {filename}")
        return path

    def rel(path):
        return quote(os.path.relpath(path, out.parent), safe="/")

    def remember(path):
        path = path.resolve()
        parents = [(project, "project"), (output, "output"), (scripts, "scripts")]
        labels = [prefix + "/" + str(path.relative_to(parent))
                  for parent, prefix in parents if path.is_relative_to(parent)]
        require(bool(labels), f"Source outside declared directories: {path}")
        if path not in sources:
            sources[path] = {"path": labels[0], "url": rel(path),
                             "sha256": digest(path)}
        return sources[path]["url"]

    def tsv(path):
        remember(path)
        return read_tsv(path)

    baseline = project / "baseline/expected/SHA256SUMS"
    status = "Core/table consistency and full-length metrics checked. No expected-output baseline supplied."
    if baseline.is_file():
        remember(baseline)
        entries = baseline.read_text().splitlines()
        require(bool(entries), "Empty expected-output manifest")
        checked = set()
        for entry in entries:
            m = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", entry)
            require(m is not None, f"Invalid manifest line: {entry}")
            h, filename = m.groups()
            path = contained(output, filename)
            require(path not in checked, f"Duplicate manifest entry: {filename}")
            checked.add(path)
            remember(path)
            require(sources[path]["sha256"] == h.lower(),
                    f"Baseline fingerprint mismatch: {filename}")
        status = (f"Expected-output fingerprint verification passed ({len(entries)} files); "
                  "core/table consistency and full-length metrics checked.")

    manifest = tsv(config / "core_manifest.tsv")
    configs = unique(manifest, ["Family"], "family")
    families = [r["Family"] for r in manifest]
    require(all(re.fullmatch(r"[A-Za-z0-9_.-]+", f) and f not in (".", "..")
                for f in families), "Unsafe family file name")
    table = tsv(tables / "CC_core_identity.tsv")
    cov_table = tsv(tables / "CC_core_coverage.tsv")
    order = [r["Taxon"] for r in table]
    require(len(order) == len(set(order)), "Duplicate taxon in C&C table")
    require(order == [r["Taxon"] for r in cov_table],
            "Identity and coverage tables have different taxon order")
    require(list(table[0]) == list(cov_table[0]) == ["Taxon"] + families,
            "C&C table columns do not match manifest")

    taxa = unique(tsv(config / "taxa.tsv"), ["Taxon_key"], "taxon")
    require(set(order) == {k[0] for k in taxa}, "Taxon table and C&C order differ")
    mapping = unique(tsv(config / "core_sequence_map.tsv"),
                     ["Family", "Sequence_ID"], "sequence mapping")
    metrics = tsv(tables / "core_metrics.tsv")
    index = unique(metrics, ["Family", "Sequence_ID"], "core metrics")
    require(set(mapping) == set(index), "Mapping and metrics key sets differ")
    for k, row in index.items():
        m = mapping[k]
        require(all(row[f] == m[f] for f in ("Taxon_key", "Candidate")),
                f"Mapping differs from core metrics: {k}")
        require(row["Taxon_key"] in order and (row["Family"],) in configs,
                f"Unresolved taxon or family: {k}")

    taxon_order = tsv(config / "taxon_order.tsv")
    require(order == [r["Taxon_key"] for r in taxon_order], "Configured taxon order differs")
    family_labels = {}
    taxon_labels = {}
    if (config / "family_labels.tsv").exists():
        family_labels = {k[0]: r["Label"] for k,r in unique(
            tsv(config / "family_labels.tsv"), ["Family"], "family label").items()}
        require(set(family_labels) <= set(families), "Unknown family label")
    if (config / "taxon_labels.tsv").exists():
        taxon_labels = {k[0]: r["Label"] + (" " + r["Detail"] if r["Detail"] else "")
                        for k,r in unique(tsv(config / "taxon_labels.tsv"),
                                          ["Taxon_key"], "taxon label").items()}
        require(set(taxon_labels) <= set(order), "Unknown taxon label")

    # Verify that plotted core values agree with the published C&C table,
    # including explicit candidates and NA cells.
    for field, rows in (("Identity_pct", table), ("Coverage_pct", cov_table)):
        for tr in rows:
            for family in families:
                hits = [r for r in metrics if r["Taxon_key"] == tr["Taxon"]
                        and r["Family"] == family]
                expected = " / ".join(
                    f'{r["Candidate"]}:{r[field]}' if r["Candidate"] else r[field]
                    for r in hits) or "NA"
                require(tr[family] == expected,
                        f"C&C {field} mismatch: {tr['Taxon']}/{family}")

    records = []
    family_info = {}
    seen = set()
    method = remember(scripts / "core_identity.py")
    for family in families:
        conf = configs[(family,)]
        start, end = int(conf["Start"]), int(conf["End"])
        require(1 <= start <= end, f"Invalid reference interval: {family}")
        core_n = end - start + 1
        alignment = remember(contained(project / "alignments", conf["Alignment"]))
        legacy = ""
        if conf.get("Legacy_results"):
            legacy_path = contained(project / "baseline/results", conf["Legacy_results"])
            if legacy_path.is_file():
                legacy = remember(legacy_path)
        core_path = audit / f"{family}_core_identity.tsv"
        full_path = audit / f"{family}_full_identity.tsv"
        core = unique(tsv(core_path), ["Species"], f"{family} core audit")
        full = unique(tsv(full_path), ["Species"], f"{family} full-length audit")
        reference = (conf["Reference"],)
        require(reference in full and reference in core, f"Missing reference: {family}")
        full_n = int(full[reference]["Core_length"])
        require(end <= full_n, f"Core exceeds full reference: {family}")
        require(core.keys() == full.keys(), f"Core/full sequence set differs: {family}")
        family_info[family] = {"reference": conf["Reference"], "start": start,
                               "end": end, "fullLength": full_n}
        for seqkey, cr in core.items():
            seqid = seqkey[0]
            k = (family, seqid)
            require(k in index, f"No mapped core metric: {k}")
            row = index[k]
            require(all(Decimal(row[f]) == Decimal(cr[f]) for f in FIELDS),
                    f"Core metric differs from audited result: {k}")
            cm = validated_metrics(cr, core_n, f"{k} core")
            fm = validated_metrics(full[seqkey], full_n, f"{k} full")
            records.append({"family": family, "taxon": row["Taxon_key"],
                            "candidate": row["Candidate"], "sequence": seqid,
                            "core": cm, "full": fm,
                            "links": {"core": rel(core_path), "full": rel(full_path),
                                      "alignment": alignment, "legacy": legacy,
                                      "method": method}})
            seen.add(k)
    require(seen == set(index), "Some core metrics were never plotted")
    require(len({(r["family"], r["taxon"], r["candidate"]) for r in records})
            == len(records), "Duplicate taxon/candidate combination")

    # Ensure no input changed during construction.
    for path, info in sources.items():
        require(digest(path) == info["sha256"], f"Input changed during generation: {path}")
    return {"version": VERSION, "generated": datetime.now(timezone.utc).isoformat(),
            "families": families, "taxa": order, "familyInfo": family_info,
            "records": records, "sources": list(sources.values()),
            "baseline": status, "familyLabels": family_labels, "taxonLabels": taxon_labels,
            "tableLink": rel(output / "html/index.html")}


HTML = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>CEPA | Comparative conservation profiles</title>
<style>
:root{color-scheme:light;--ink:#233249;--muted:#59697b;--line:#dce3ea;--paper:#fff;--back:#f3f5f8}
*{box-sizing:border-box}body{margin:0;background:var(--back);color:var(--ink);
font:15px/1.5 system-ui,-apple-system,sans-serif}main{max-width:1800px;margin:auto;padding:28px}
header{margin:0 0 20px}h1{font-size:clamp(21px,2.3vw,31px);line-height:1.2;margin:0 0 8px}
h2{font-size:19px;margin:0 0 10px}p{margin:7px 0}a{color:#175c95}small,.muted{color:var(--muted)}
.good{color:#216b44;font-weight:600}.panel{background:var(--paper);border:1px solid var(--line);
border-radius:12px;padding:18px;margin-bottom:16px}.controls{display:flex;gap:14px;align-items:end;flex-wrap:wrap}
label{font-weight:600}select,button{font:inherit;color:var(--ink);background:white;border:1px solid #aebdca;
border-radius:6px;padding:7px 11px}button{cursor:pointer}button.primary{background:#234c73;color:white;border-color:#234c73}
button:hover,select:hover{border-color:#346f9f}button:focus-visible,select:focus-visible,a:focus-visible{outline:3px solid #86b2e5}
.families{display:flex;gap:8px 16px;flex-wrap:wrap;margin-top:14px} .families label{display:inline-flex;align-items:center;gap:5px}
.families input{accent-color:#234c73}.swatch{width:19px;height:4px;display:inline-block}
.chart-scroll{overflow-x:auto}svg#chart{width:100%;min-width:1000px;display:block;height:auto}
svg [tabindex]{cursor:pointer}svg [tabindex]:focus{outline:none;stroke:#111;stroke-width:3}
.points-list{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:12px}.details-grid{display:grid;
grid-template-columns:repeat(auto-fit,minmax(310px,1fr));gap:10px}.record{border:1px solid var(--line);border-radius:8px;padding:11px;min-width:0}
.record h3{margin:0 0 5px;font-size:16px;overflow-wrap:anywhere}.record p{overflow-wrap:anywhere}
.record dl{display:grid;grid-template-columns:1fr auto;gap:2px 12px;margin:8px 0}.record dt{color:var(--muted)}.record dd{margin:0;font-variant-numeric:tabular-nums}
.links{display:flex;gap:12px;flex-wrap:wrap}details summary{cursor:pointer;font-weight:600}
table{border-collapse:collapse;width:100%;font-size:13px}td,th{padding:6px;border-bottom:1px solid var(--line);text-align:left;overflow-wrap:anywhere}
.hash{font-family:monospace;word-break:break-all}.spacer{flex:1}.sub{font-size:13px}
@media(max-width:680px){main{padding:12px}.panel{padding:12px}}
</style></head>
<body><main>
<header><h1>CEPA — Comparative Evolutionary Protein Analyzer</h1>
<p>Comparative conservation profiles · <a id="table-link">Return to C&amp;C table</a></p>
<p id="baseline" class="good"></p></header>
<section class="panel">
<div class="controls">
<label>Metric<br><select id="metric"><option value="identity">Identity (%)</option><option value="coverage">Coverage (%)</option></select></label>
<label>Reference interval<br><select id="interval"><option value="core">Defined core</option><option value="full">Full length</option></select></label>
<button id="all" type="button">Select all</button><button id="none" type="button">Clear selection</button>
<div class="spacer"></div><button id="tsv" type="button">Export plotted TSV</button><button class="primary" id="svg" type="button">Export SVG</button>
</div><div class="families" id="families"></div>
</section>
<section class="panel"><div class="chart-scroll"><svg id="chart" xmlns="http://www.w3.org/2000/svg" role="group" aria-label="Comparative protein profiles"></svg></div>
<p class="muted sub">Taxa are categorical and retain C&amp;C table order. Lines connect adjacent single observations only; gaps are missing data, not zero. Multiple candidates are displayed separately and break the line. Select a point or taxon to inspect its evidence.</p></section>
<section id="evidence" class="panel"><h2>Sequence-level evidence</h2>
<p id="detail-intro" class="muted">Select a point or a taxon label to inspect the underlying values.</p><div id="details" class="details-grid"></div></section>
<section class="panel"><details><summary>Data provenance and metric definitions</summary>
<p>Identity = identical canonical amino acids / reference interval length × 100. Coverage = non-gap occupancy / reference interval length × 100. Insertions are excluded from these denominators. Full-length results use the same engine across the complete reference.</p>
<p>If an expected-output manifest is provided, its listed files are verified during generation. Source fingerprints below document the plotted snapshot, not independent numerical validation of files absent from that manifest.</p>
<p id="generated" class="muted"></p><div style="overflow-x:auto"><table><thead><tr><th>Source file</th><th>SHA-256 at generation</th></tr></thead><tbody id="sources"></tbody></table></div>
</details></section>
<noscript>JavaScript must be enabled to render the local graph.</noscript>
</main>
<script id="data" type="application/json">__DATA__</script>
<script>
"use strict";
const data=JSON.parse(document.getElementById("data").textContent);
const $=id=>document.getElementById(id);
const svg=$("chart"), NS="http://www.w3.org/2000/svg";
const colors=["#142c59","#d27617","#008079","#a4488d","#c83e36","#587d2b","#6d629b","#537a9d"];
const dashes=["","8 4","3 3","10 4 2 4","", "2 4","12 5"];
const palette=new Map(data.families.map((f,i)=>[f,{color:colors[i%colors.length],dash:dashes[i%dashes.length]}]));
const name=f=>Object.hasOwn(data.familyLabels,f)?data.familyLabels[f]:f;
const taxonName=t=>Object.hasOwn(data.taxonLabels,t)?data.taxonLabels[t]:t.replaceAll("_"," ");
let selected=new Set(data.families), detailTaxon=null, focused=null;
const by=new Map();
for(const r of data.records){const k=JSON.stringify([r.family,r.taxon]);if(!by.has(k))by.set(k,[]);by.get(k).push(r);}
const hits=(f,t)=>by.get(JSON.stringify([f,t]))||[];
const current=()=>({metric:$("metric").value,interval:$("interval").value});
function el(tag,attrs={},content){const n=document.createElementNS(NS,tag); for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);if(content!==undefined)n.textContent=content;return n;}
function add(tag,attrs,content){const n=el(tag,attrs,content);svg.append(n);return n;}
function text(x,y,s,attrs={}){return add("text",{x,y,fill:"#233249","font-family":"Arial, sans-serif","font-size":14,...attrs},s);}
function line(x1,y1,x2,y2,attrs={}){return add("line",{x1,y1,x2,y2,...attrs});}
function link(label,url){const a=document.createElement("a");a.textContent=label;a.href=url;return a;}
function act(node,fn,label){node.setAttribute("tabindex","0");node.setAttribute("role","button");node.setAttribute("aria-label",label);
node.addEventListener("click",fn);node.addEventListener("keydown",e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();fn();}});}
function show(t,record=null){detailTaxon=t;focused=record;const {interval}=current();
$("detail-intro").textContent=taxonName(t)+(record?" — selected "+name(record.family)+(record.candidate?" "+record.candidate:""):" — all selected families");
$("details").replaceChildren();
let rows=data.records.filter(r=>r.taxon===t&&selected.has(r.family));if(record&&rows.includes(record))rows=[record,...rows.filter(r=>r!==record)];
if(!rows.length){$("details").textContent="No observations for this taxon among the selected families.";return;}
for(const r of rows){const v=r[interval],f=data.familyInfo[r.family],card=document.createElement("article");card.className="record";
if(r===record)card.style.borderColor=palette.get(r.family).color;
const h=document.createElement("h3");h.textContent=name(r.family)+(r.candidate?" · candidate "+r.candidate:"");card.append(h);
const p=document.createElement("p");p.textContent="Sequence: "+r.sequence;card.append(p);
const ref=document.createElement("p");ref.className="muted";ref.textContent="Reference: "+f.reference+" · "+(interval==="core"?f.start+"–"+f.end:"1–"+f.fullLength);card.append(ref);
const dl=document.createElement("dl");
for(const [k,w] of [["Identity",v.identity+"%"],["Coverage",v.coverage+"%"],["Reference length",v.length],["Identical residues",v.identical],["Insertions",v.insertions],["Deletions",v.deletions]]){const dt=document.createElement("dt"),dd=document.createElement("dd");dt.textContent=k;dd.textContent=w;dl.append(dt,dd);}
card.append(dl);const links=document.createElement("div");links.className="links";links.append(link("Alignment",r.links.alignment),link("Result TSV",r.links[interval]),link("Calculation code",r.links.method));if(interval==="core"&&r.links.legacy)links.append(link("Legacy baseline",r.links.legacy));card.append(links);$("details").append(card);}
}
function render(){
const {metric,interval}=current();svg.replaceChildren();
const families=data.families.filter(f=>selected.has(f));
const L=Math.max(79,Math.ceil(taxonName(data.taxa[0]).length*4.2+20)),R=45;
const W=Math.max(1120,L+R+data.taxa.length*57,L+R+Math.max(0,...families.map(f=>55+name(f).length*8)));
let legendWidth=L,legendRows=1;for(const f of families){const fw=55+name(f).length*8;if(legendWidth+fw>W-R){legendWidth=L;legendRows++;}legendWidth+=fw;}
const T=110+(legendRows-1)*22,B=T+370;
const H=B+Math.max(235,Math.max(...data.taxa.map(t=>taxonName(t).length))*7+70);
svg.setAttribute("viewBox",`0 0 ${W} ${H}`);
svg.setAttribute("width",W);svg.setAttribute("height",H);
add("rect",{width:W,height:H,fill:"#ffffff"});
text(L,30,"Reference-normalised "+metric+" — "+(interval==="core"?"defined core":"full length"),{"font-size":23,"font-weight":700});
let lx=L,ly=57;
for(const f of families){const col=palette.get(f);
const fWidth=55+name(f).length*8;if(lx+fWidth>W-R){lx=L;ly+=22;}
line(lx,ly-4,lx+24,ly-4,{stroke:col.color,"stroke-width":2.8,"stroke-dasharray":col.dash});
text(lx+31,ly,name(f),{"font-size":14});lx+=fWidth;}
const x=i=>data.taxa.length===1?(L+W-R)/2:L+(W-R-L)*i/(data.taxa.length-1);
const y=v=>B-(B-T)*Number(v)/100;
for(let tick=0;tick<=100;tick+=20){const yy=y(tick);line(L,yy,W-R,yy,{stroke:tick===0?"#6a7785":"#e0e6ed","stroke-width":1});text(L-12,yy+5,tick+"%",{"text-anchor":"end",fill:"#506174","font-size":13});}
line(L,T,L,B,{stroke:"#6a7785"});
const axis=text(23,(T+B)/2,metric==="identity"?"Identity (%)":"Coverage (%)",{"text-anchor":"middle","font-weight":600});axis.setAttribute("transform",`rotate(-90 23 ${(T+B)/2})`);
for(let i=0;i<data.taxa.length;i++){const t=data.taxa[i],xx=x(i);
line(xx,B,xx,B+6,{stroke:"#6a7785"});const label=text(xx,B+13,taxonName(t),{"text-anchor":"end","font-size":13,transform:`rotate(-58 ${xx} ${B+13})`});
act(label,()=>show(t),"Inspect "+taxonName(t));}
for(const f of families){const {color,dash}=palette.get(f);let prev=null;
for(let i=0;i<data.taxa.length;i++){const rows=hits(f,data.taxa[i]);if(rows.length!==1){prev=null;continue;}
const r=rows[0],p=[x(i),y(r[interval][metric])];if(prev)line(...prev,...p,{stroke:color,"stroke-width":2.5,"stroke-dasharray":dash,fill:"none","stroke-linecap":"round"});prev=p;}}
for(const f of families){const {color}=palette.get(f);
for(let i=0;i<data.taxa.length;i++){const rows=hits(f,data.taxa[i]);for(let j=0;j<rows.length;j++){const r=rows[j],v=r[interval],off=rows.length>1?(j-(rows.length-1)/2)*Math.min(10,30/rows.length):0,xx=x(i)+off,yy=y(v[metric]);
const n=rows.length>1?add("polygon",{points:`${xx},${yy-5} ${xx+5},${yy} ${xx},${yy+5} ${xx-5},${yy}`,fill:color,stroke:"#fff","stroke-width":1.15}):add("circle",{cx:xx,cy:yy,r:4.5,fill:color,stroke:"#fff","stroke-width":1.1});
const desc=taxonName(r.taxon)+" · "+name(f)+(r.candidate?" · "+r.candidate:"")+" · Identity "+v.identity+"% · Coverage "+v.coverage+"%";
n.append(el("title",{},desc));act(n,()=>show(r.taxon,r),desc);}}}
if(!families.length)text((L+W-R)/2,(T+B)/2,"Select a protein family",{"text-anchor":"middle","font-size":20,fill:"#59697b"});
text(L,H-27,"Categorical taxon order · missing observations are gaps · diamonds = multiple candidates",{"font-size":13,fill:"#506174"});
text(L,H-9,"CEPA | Reference intervals and source data: see accompanying report",{"font-size":12,fill:"#506174"});
if(detailTaxon)show(detailTaxon,focused);
}
function download(content,type,filename){const blob=new Blob([content],{type});const url=URL.createObjectURL(blob),a=document.createElement("a");a.href=url;a.download=filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);}
function selectAll(state){selected=new Set(state?data.families:[]);for(const box of $("families").querySelectorAll("input"))box.checked=state;render();}
for(const f of data.families){const l=document.createElement("label"),box=document.createElement("input"),sw=document.createElement("span");
box.type="checkbox";box.checked=true;box.value=f;box.addEventListener("change",()=>{if(box.checked)selected.add(f);else selected.delete(f);render();});
sw.className="swatch";sw.style.background=palette.get(f).color;l.append(box,sw,document.createTextNode(name(f)));$("families").append(l);}
$("metric").addEventListener("change",render);$("interval").addEventListener("change",render);
$("all").addEventListener("click",()=>selectAll(true));$("none").addEventListener("click",()=>selectAll(false));
$("svg").addEventListener("click",()=>{const {metric,interval}=current();const copy=svg.cloneNode(true);
for(const n of copy.querySelectorAll("[tabindex]")){n.removeAttribute("tabindex");n.removeAttribute("role");n.removeAttribute("aria-label");}
download('<?xml version="1.0" encoding="UTF-8"?>\n'+new XMLSerializer().serializeToString(copy),"image/svg+xml",`CEPA_${interval}_${metric}.svg`);});
$("tsv").addEventListener("click",()=>{const {metric,interval}=current();const lines=[["Taxon","Family","Candidate","Sequence_ID","Reference","Start","End","Identity_pct","Coverage_pct","Core_length","Identical","Insertions","Deletions","Plotted_metric","Plotted_value"]];
for(const t of data.taxa)for(const f of data.families)if(selected.has(f))for(const r of hits(f,t)){const v=r[interval],info=data.familyInfo[f];lines.push([t,f,r.candidate,r.sequence,info.reference,interval==="core"?info.start:1,interval==="core"?info.end:info.fullLength,v.identity,v.coverage,v.length,v.identical,v.insertions,v.deletions,metric,v[metric]]);}
download(lines.map(row=>row.join("\t")).join("\n")+"\n","text/tab-separated-values",`CEPA_${interval}_${metric}.tsv`);});
$("table-link").href=data.tableLink;$("baseline").textContent=data.baseline;$("generated").textContent="Graph module "+data.version+" · Generated "+data.generated;
for(const s of data.sources){const tr=document.createElement("tr"),p=document.createElement("td"),h=document.createElement("td");p.append(link(s.path,s.url));h.textContent=s.sha256;h.className="hash";tr.append(p,h);$("sources").append(tr);}
render();
</script></body></html>
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True, type=Path,
                        help="Project containing config/ and alignments/")
    parser.add_argument("--output", required=True, type=Path,
                        help="Analysis output directory containing audit/ and tables/")
    args = parser.parse_args()
    project = args.project.resolve()
    output = args.output.resolve()
    require(not output.is_relative_to(project), "Output must be outside input project")
    out = output / "html/profiles.html"
    require(out.resolve().is_relative_to(output), "HTML output path escapes output directory")
    data = assemble(project, output, out)
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False).replace("<", "\\u003c")
    page = HTML.replace("__DATA__", payload, 1)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", dir=out.parent, encoding="utf-8",
                                         prefix=".cepa-graph-", delete=False) as f:
            tmp = Path(f.name)
            f.write(page)
        os.replace(tmp, out)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()
    print(data["baseline"])
    print(f"PASS: {len(data['records'])} sequence records, "
          f"{len(data['families'])} families, {len(data['taxa'])} comparison units")
    print("PASS: core values agree with generated TSVs and C&C table; full-length keys and metrics checked")
    print(f"Written: {out}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, ArithmeticError, subprocess.CalledProcessError) as exc:
        print(f"CEPA graphical report FAILED: {exc}", file=sys.stderr)
        sys.exit(1)
