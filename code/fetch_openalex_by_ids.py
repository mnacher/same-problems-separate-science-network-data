"""Fetch full OpenAlex records (all authorships) for a list of work IDs.
Usage:  python fetch_openalex_by_ids.py ids_mentalhealth.txt works_mentalhealth.jsonl
        python fetch_openalex_by_ids.py ids_mch.txt works_mch.jsonl
Optional: set OPENALEX_API_KEY and OPENALEX_EMAIL environment variables first.
Only the Python standard library is used. Resumes if interrupted."""
import json, os, sys, time, urllib.parse, urllib.request
src, dst = sys.argv[1], sys.argv[2]
ids = [l.strip() for l in open(src, encoding="utf-8") if l.strip()]
done = set()
if os.path.exists(dst):
    for l in open(dst, encoding="utf-8"):
        try: done.add(json.loads(l)["id"].rsplit("/", 1)[-1])
        except Exception: pass
todo = [i for i in ids if i not in done]
print(f"{len(ids)} ids, {len(done)} already fetched, {len(todo)} to go")
key, mail = os.environ.get("OPENALEX_API_KEY", ""), os.environ.get("OPENALEX_EMAIL", "")
sel = "id,doi,publication_year,type,primary_topic,authorships"
with open(dst, "a", encoding="utf-8") as f:
    for k in range(0, len(todo), 50):
        chunk = todo[k:k + 50]
        q = {"filter": "openalex:" + "|".join(chunk), "select": sel, "per-page": "50"}
        if key: q["api_key"] = key
        if mail: q["mailto"] = mail
        url = "https://api.openalex.org/works?" + urllib.parse.urlencode(q)
        for attempt in range(6):
            try:
                with urllib.request.urlopen(url, timeout=60) as r:
                    data = json.load(r); break
            except Exception as e:
                print("retry", attempt, e); time.sleep(2 ** attempt)
        else:
            sys.exit("gave up; rerun the same command to resume")
        for w in data["results"]:
            f.write(json.dumps(w, ensure_ascii=False) + "\n")
        print(f"{min(k + 50, len(todo))}/{len(todo)}")
        time.sleep(0.15)
print("done ->", dst)
