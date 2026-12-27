#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fetch full-text articles (Methods, Results, Tables, Figure Captions — excluding References)
for all 20 studies (S01-S20) from Europe PMC / NCBI PMC E-utilities and compile them into:
  1. all_20_articles_fulltext.txt   (single combined file ready for L1 extraction)
  2. l1_fetch_status.csv            (audit log of fetch status, tables/figures count, manual PDF flags)
  3. fulltexts_by_study/S01_*.txt   (per-study text files)

Zero external dependencies (Python 3 standard library only).
Usage:
    python fetch_l1_fulltexts.py
"""

import csv
import os
import re
import ssl
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

STUDIES = [
    ("S01", "40985028", "PMC12450374", "MinWei75/Raw-data"),
    ("S02", "41162968", "PMC12574034", "LCFGChipmunt/brcagenie"),
    ("S03", "42169063", "PMC13474601", "RafaelBotan/CorePAM-Study"),
    ("S04", "42318471", "PMC13272372", "drdyzhanglu/Gynecology"),
    ("S05", "37058053", "PMC10101303", "njmushy/LUAD-lncRNA"),
    ("S06", "38911338", "PMC11192641", "Lizhiyongjuan/Code"),
    ("S07", "38694875", "PMC11061395", "GuangyaoCai/disulfidptosis_oc"),
    ("S08", "37685980", "PMC10487765", "dedebiao/mRPS"),
    ("S09", "42792842", "PMC13604810", "dr-gu/HNSCC-SNI-public"),
    ("S10", "42095023", "PMC13143230", "LiuTD123/CRCpalmitoylation"),
    ("S11", "34552618", "PMC8450508",  "daweiwong/expert-spork"),
    ("S12", "35656315", "PMC9152249",  "Linjie0120/DNA-damage-repair-genes-of-CCRCC"),
    ("S13", "35741755", "PMC9222264",  "YUANTTX/mRNAsi-OC"),
    ("S14", "37303739", "PMC10208083", "yexian123/ARLs-HNSCC-analysis"),
    ("S15", "39119106", "PMC11308995", "KevenLoo/My-New-Raw-Data"),
    ("S16", "32908814", "PMC7450318",  "zhouwenqing789/TCGA-MODEL-LCNRNA-BRCA"),
    ("S17", "38076064", "PMC10703629", "xchen1212/BLCA_Fatty_acid"),
    ("S18", "42935705", "PMC13696149", "crc-ml-research/CRC-prognostic-machine-learning"),
    ("S19", "41201629", "PMC12595158", "zengwithhands122317/code2025.9"),
    ("S20", "36384476", "PMC9667687",  "qiulin961028/ferroptosis-related-lncRNAs"),
]

HEADERS = {
    "User-Agent": "L1-MetaResearch-Fetcher/1.0 (Academic Meta-Research Audit)"
}
SSL_CTX = ssl.create_default_context()


def clean_ws(text):
    if not text:
        return ""
    return re.sub(r"\s+", " ", text).strip()


def elem_text(elem):
    if elem is None:
        return ""
    return clean_ws("".join(elem.itertext()))


def http_get(url, timeout=30, retries=2):
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            if attempt < retries:
                time.sleep(1.5 * (attempt + 1))
            else:
                return None


def fetch_jats_xml(pmcid):
    """Try Europe PMC first, then NCBI PMC E-utilities."""
    urls = [
        ("EuropePMC", f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"),
        ("NCBI_PMC",  f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml"),
    ]
    for source, url in urls:
        xml_str = http_get(url, timeout=40, retries=2)
        if not xml_str:
            continue
        # Verify it actually contains an <article> and <body>
        if "<body" in xml_str and ("<article" in xml_str or "<pmc-articleset" in xml_str):
            try:
                root = ET.fromstring(xml_str)
                article = root if root.tag.endswith("article") else root.find(".//article")
                if article is not None and article.find(".//body") is not None:
                    return source, article
            except ET.ParseError:
                continue
    return None, None


def fetch_pubmed_abstract(pmid):
    """Fallback: fetch metadata + abstract from PubMed if full-text XML is restricted/embargoed."""
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={pmid}&retmode=xml"
    xml_str = http_get(url, timeout=30, retries=2)
    if not xml_str:
        return None
    try:
        root = ET.fromstring(xml_str)
    except ET.ParseError:
        return None

    title = elem_text(root.find(".//ArticleTitle"))
    journal = elem_text(root.find(".//Journal/Title"))
    year = elem_text(root.find(".//JournalIssue/PubDate/Year")) or elem_text(root.find(".//JournalIssue/PubDate/MedlineDate"))
    authors = []
    for a in root.findall(".//AuthorList/Author"):
        ln = elem_text(a.find("LastName"))
        ini = elem_text(a.find("Initials"))
        if ln:
            authors.append(f"{ln} {ini}".strip())
    abs_parts = []
    for ab in root.findall(".//Abstract/AbstractText"):
        lbl = ab.attrib.get("Label", "")
        txt = elem_text(ab)
        abs_parts.append(f"{lbl}: {txt}" if lbl else txt)
    return {
        "title": title,
        "journal": journal,
        "year": year,
        "first_author": authors[0] if authors else "",
        "authors": ", ".join(authors[:10]) + (" et al." if len(authors) > 10 else ""),
        "abstract": "\n".join(abs_parts),
    }


def extract_table(tw):
    """Convert a JATS <table-wrap> element into readable pipe-separated rows."""
    lines = []
    lbl = elem_text(tw.find("label"))
    cap = elem_text(tw.find("caption"))
    header_line = " — ".join(p for p in [lbl, cap] if p)
    if header_line:
        lines.append(f"[TABLE] {header_line}")
    else:
        lines.append("[TABLE]")

    for tr in tw.findall(".//tr"):
        cells = [elem_text(c) for c in tr.findall("./th") + tr.findall("./td")]
        if any(cells):
            lines.append(" | ".join(cells))

    foot = elem_text(tw.find("table-wrap-foot"))
    if foot:
        lines.append(f"Table footnote: {foot}")
    return "\n".join(lines)


def extract_section(sec, level=1):
    """Recursively extract JATS <sec> while skipping inline tables/figs (extracted separately)."""
    out = []
    title_el = sec.find("title")
    if title_el is not None:
        t = elem_text(title_el)
        if t:
            prefix = "#" * min(level + 1, 4)
            out.append(f"\n{prefix} {t}")

    for child in sec:
        tag = child.tag.split("}")[-1]
        if tag == "p":
            txt = elem_text(child)
            if txt:
                out.append(txt)
        elif tag == "list":
            for li in child.findall(".//list-item"):
                txt = elem_text(li)
                if txt:
                    out.append(f"- {txt}")
        elif tag == "sec":
            out.append(extract_section(child, level=level + 1))
    return "\n".join(out)


def parse_jats_article(article):
    """Parse metadata, abstract, body, tables, figure captions, and supplementary mentions."""
    meta = article.find(".//article-meta")
    jmeta = article.find(".//journal-meta")

    title = elem_text(meta.find(".//title-group/article-title")) if meta is not None else ""
    journal = elem_text(jmeta.find(".//journal-title")) if jmeta is not None else ""
    year = ""
    if meta is not None:
        for pd_el in meta.findall("pub-date"):
            y = elem_text(pd_el.find("year"))
            if y:
                year = y
                break
    doi = ""
    if meta is not None:
        for aid in meta.findall("article-id"):
            if aid.attrib.get("pub-id-type") == "doi":
                doi = elem_text(aid)
                break

    authors = []
    if meta is not None:
        for contrib in meta.findall(".//contrib[@contrib-type='author']"):
            sn = elem_text(contrib.find(".//surname"))
            gn = elem_text(contrib.find(".//given-names"))
            if sn:
                authors.append(f"{sn} {gn}".strip())

    # Abstract
    abs_lines = []
    if meta is not None:
        for ab in meta.findall("abstract"):
            for p in ab.iter():
                tag = p.tag.split("}")[-1]
                if tag == "title":
                    t = elem_text(p)
                    if t and t.lower() != "abstract":
                        abs_lines.append(f"[{t}]")
                elif tag == "p":
                    t = elem_text(p)
                    if t:
                        abs_lines.append(t)
    abstract = "\n".join(abs_lines)

    # Body (skip references)
    body = article.find(".//body")
    body_parts = []
    if body is not None:
        for child in body:
            tag = child.tag.split("}")[-1]
            if tag == "sec":
                body_parts.append(extract_section(child, level=1))
            elif tag == "p":
                t = elem_text(child)
                if t:
                    body_parts.append(t)
    body_text = "\n".join(body_parts)

    # Tables (anywhere in article)
    tables = [extract_table(tw) for tw in article.findall(".//table-wrap")]

    # Figure captions (anywhere in article)
    figs = []
    for fg in article.findall(".//fig"):
        lbl = elem_text(fg.find("label"))
        cap = elem_text(fg.find("caption"))
        if lbl or cap:
            figs.append(f"[FIGURE] {lbl}: {cap}" if lbl else f"[FIGURE] {cap}")

    # Supplementary material mentions
    supps = []
    for sm in article.findall(".//supplementary-material"):
        lbl = elem_text(sm.find("label"))
        cap = elem_text(sm.find("caption"))
        if lbl or cap:
            supps.append(f"[SUPP] {lbl}: {cap}" if lbl else f"[SUPP] {cap}")

    return {
        "title": title,
        "journal": journal,
        "year": year,
        "doi": doi,
        "first_author": authors[0] if authors else "",
        "authors": ", ".join(authors[:10]) + (" et al." if len(authors) > 10 else ""),
        "abstract": abstract,
        "body": body_text,
        "tables": tables,
        "figures": figs,
        "supps": supps,
    }


def main():
    out_dir = "fulltexts_by_study"
    os.makedirs(out_dir, exist_ok=True)

    combined_blocks = []
    status_rows = []

    print(f"Starting full-text fetch for {len(STUDIES)} studies...\n")

    for sid, pmid, pmcid, repo in STUDIES:
        print(f"[{sid}] Fetching {pmcid} (PMID: {pmid}) ... ", end="", flush=True)
        source, article = fetch_jats_xml(pmcid)

        if article is not None:
            parsed = parse_jats_article(article)
            status = f"OK_FULLTEXT ({source})"
            needs_manual = "No"
            n_tables = len(parsed["tables"])
            n_figs = len(parsed["figures"])

            block_lines = [
                "=" * 95,
                f"STUDY_ID: {sid} | PMID: {pmid} | PMCID: {pmcid} | REPO: {repo}",
                f"SOURCE:   {source} | YEAR: {parsed['year']} | JOURNAL: {parsed['journal']}",
                f"FIRST_AUTHOR: {parsed['first_author']} | DOI: {parsed['doi']}",
                f"TITLE:    {parsed['title']}",
                "=" * 95,
                "\n## ABSTRACT",
                parsed["abstract"],
                "\n## FULL TEXT (BODY)",
                parsed["body"],
            ]
            if parsed["tables"]:
                block_lines.append("\n## TABLES")
                block_lines.append("\n\n".join(parsed["tables"]))
            if parsed["figures"]:
                block_lines.append("\n## FIGURE CAPTIONS")
                block_lines.append("\n".join(parsed["figures"]))
            if parsed["supps"]:
                block_lines.append("\n## SUPPLEMENTARY DESCRIPTIONS")
                block_lines.append("\n".join(parsed["supps"]))

            block_text = "\n".join(block_lines) + "\n\n"
            print(f"OK ({source}) | {len(block_text):,} chars | {n_tables} tables | {n_figs} figs")
        else:
            pm = fetch_pubmed_abstract(pmid)
            status = "ABSTRACT_ONLY_NEEDS_MANUAL_PDF"
            needs_manual = "Yes"
            n_tables = 0
            n_figs = 0
            if pm:
                block_text = (
                    "=" * 95 + "\n"
                    f"STUDY_ID: {sid} | PMID: {pmid} | PMCID: {pmcid} | REPO: {repo}\n"
                    f"SOURCE:   PubMed_Abstract_Fallback (FULLTEXT XML UNAVAILABLE — MANUAL PDF NEEDED)\n"
                    f"YEAR:     {pm['year']} | JOURNAL: {pm['journal']} | FIRST_AUTHOR: {pm['first_author']}\n"
                    f"TITLE:    {pm['title']}\n"
                    + "=" * 95 + "\n\n## ABSTRACT\n" + pm["abstract"] + "\n\n"
                )
            else:
                block_text = (
                    "=" * 95 + "\n"
                    f"STUDY_ID: {sid} | PMID: {pmid} | PMCID: {pmcid} | REPO: {repo}\n"
                    "SOURCE:   FAILED (MANUAL PDF NEEDED)\n"
                    + "=" * 95 + "\n\n"
                )
            print("ABSTRACT ONLY / FAILED -> Manual PDF needed")

        combined_blocks.append(block_text)

        per_file = os.path.join(out_dir, f"{sid}_{pmid}_{pmcid}.txt")
        with open(per_file, "w", encoding="utf-8") as f:
            f.write(block_text)

        status_rows.append({
            "study_id": sid,
            "pmid": pmid,
            "pmcid": pmcid,
            "status": status,
            "needs_manual_pdf": needs_manual,
            "chars": len(block_text),
            "n_tables": n_tables,
            "n_figures": n_figs,
        })

        # Polite rate limiting for Europe PMC / NCBI
        time.sleep(0.5)

    combined_path = "all_20_articles_fulltext.txt"
    with open(combined_path, "w", encoding="utf-8") as f:
        f.write("\n".join(combined_blocks))

    status_path = "l1_fetch_status.csv"
    with open(status_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(status_rows[0].keys()))
        writer.writeheader()
        writer.writerows(status_rows)

    ok_count = sum(1 for r in status_rows if r["needs_manual_pdf"] == "No")
    manual_ids = [r["study_id"] for r in status_rows if r["needs_manual_pdf"] == "Yes"]
    size_mb = os.path.getsize(combined_path) / (1024 * 1024)

    print("\n" + "=" * 75)
    print(f"DONE! Full text fetched: {ok_count} / {len(STUDIES)}")
    print(f"Combined file : {combined_path} ({size_mb:.2f} MB)")
    print(f"Status report : {status_path}")
    print(f"Per-study dir : {out_dir}/")
    if manual_ids:
        print(f"Studies needing manual PDF download: {', '.join(manual_ids)}")
    else:
        print("All 20 articles fetched with full text!")
    print("=" * 75)


if __name__ == "__main__":
    main()
