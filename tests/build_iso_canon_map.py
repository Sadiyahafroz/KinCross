"""Builds data/iso_canon_map.json: reviewed human UniProt entries whose isoform 1 (ACC-1) is NOT the canonical (displayed) isoform,
with the id of the canonical isoform. Source: one UniProt REST stream (organism 9606, reviewed), field cc_alternative_products.
Run on the server (needs outbound access to rest.uniprot.org). Usage: python3 build_iso_canon_map.py OUT.json"""
import json, sys, time, urllib.request
url = ("https://rest.uniprot.org/uniprotkb/stream?format=json&fields=accession,cc_alternative_products"
       "&query=%28organism_id%3A9606%29+AND+%28reviewed%3Atrue%29")
d = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "kincross-lab-build"}), timeout=300).read())
out = {}
n_iso = 0
for e in d["results"]:
    acc = e["primaryAccession"]
    for c in e.get("comments", []):
        if c.get("commentType") != "ALTERNATIVE PRODUCTS":
            continue
        n_iso += 1
        isos = c.get("isoforms", [])
        disp = [i for i in isos if i.get("isoformSequenceStatus") == "Displayed"]
        one = [i for i in isos if (acc + "-1") in i.get("isoformIds", [])]
        if one and disp and one[0].get("isoformSequenceStatus") != "Displayed":
            out[acc] = disp[0]["isoformIds"][0]
json.dump({"retrieved": time.strftime("%Y-%m-%d"), "source": "UniProtKB reviewed human, cc_alternative_products", "entries_with_isoforms": n_iso,
           "canonical_isoform_of_entries_where_isoform1_differs": out}, open(sys.argv[1], "w"), indent=0)
print(len(d["results"]), "entries;", n_iso, "with isoforms;", len(out), "where isoform 1 is not canonical")
