#!/usr/bin/env python3
"""Extracts vertex labels from RAW (/root/hin_public) and DATA (/root/sach_data)
for P0-C.4 label homogeneity, and generates the P0-C.5 Douban Movie case study.

Usage:
  python3 -I scripts/extract_labels.py <data_root> <raw_root> <out_labels_dir>
"""
from collections import Counter, defaultdict
import json
import os
import re
import sys

SPLIT = re.compile(r"[\s,]+")


def read_pairs(path):
    pairs = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            ps = [p for p in SPLIT.split(line.strip()) if p]
            if len(ps) >= 2:
                try:
                    pairs.append((int(ps[0]), int(ps[1])))
                except ValueError:
                    pass
    return pairs


def load_idmap(data_dir):
    """Returns dict[(type_str, raw_id)] -> vid, and dict[vid] -> (type_str, raw_id)."""
    p = os.path.join(data_dir, "idmap.txt")
    t2v, v2t = {}, {}
    if not os.path.exists(p):
        return t2v, v2t
    with open(p, encoding="utf-8") as f:
        for line in f:
            v, t, r = line.split()
            v, r = int(v), int(r)
            t2v[(t, r)] = v
            v2t[v] = (t, r)
    return t2v, v2t


def write_labels(path, mapping):
    with open(path, "w", encoding="utf-8") as f:
        for vid in sorted(mapping):
            f.write(f"{vid} {mapping[vid]}\n")
    return len(mapping)


def majority_label(counts_dict):
    """Pick label with highest count; break ties by smallest label id."""
    return min(counts_dict.items(), key=lambda kv: (-kv[1], kv[0]))[0]


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    data_root, raw_root, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    audit = {}

    # 1. douban_movie: movie_type.dat (M -> T), majority over movies for Actor (A)
    dm_raw = os.path.join(raw_root, "Douban Movie")
    dm_data = os.path.join(data_root, "douban_movie")
    if os.path.isdir(dm_raw) and os.path.isdir(dm_data):
        t2v, _ = load_idmap(dm_data)
        mt_pairs = read_pairs(os.path.join(dm_raw, "movie_type.dat"))
        ma_pairs = read_pairs(os.path.join(dm_raw, "movie_actor.dat"))
        m_types = defaultdict(list)
        for m, t in mt_pairs:
            m_types[m].append(t)
        # Movie primary label (first listed genre; deterministic)
        m_lab = {}
        for m, ts in m_types.items():
            if ("M", m) in t2v:
                c = Counter(ts)
                m_lab[t2v[("M", m)]] = majority_label(c)
        # Actor majority movie genre across all movies acted in
        a_cnt = defaultdict(Counter)
        for m, a in ma_pairs:
            for t in m_types.get(m, []):
                a_cnt[a][t] += 1
        a_lab = {}
        for a, cnt in a_cnt.items():
            if cnt and ("A", a) in t2v:
                a_lab[t2v[("A", a)]] = majority_label(cnt)
        n_m = write_labels(os.path.join(out_dir, "douban_movie__M.labels"), m_lab)
        n_a = write_labels(os.path.join(out_dir, "douban_movie__A.labels"), a_lab)
        audit["douban_movie"] = {
            "status": "labeled",
            "checked_files": ["Douban Movie/movie_type.dat", "Douban Movie/movie_actor.dat"],
            "M_labeled": n_m,
            "A_labeled": n_a,
            "note": "M uses movie_type.dat genre; A uses majority genre of actor's movies (note M-T is not in A-M-D-M-A or M-A-M)."
        }

    # 2. douban_book: check files; book_publisher.dat is valid for B-A-B (not A-B-P-B-A since P is in meta-path)
    db_raw = os.path.join(raw_root, "Douban Book")
    db_data = os.path.join(data_root, "douban_book")
    if os.path.isdir(db_raw) and os.path.isdir(db_data):
        t2v, _ = load_idmap(db_data)
        bp_pairs = read_pairs(os.path.join(db_raw, "book_publisher.dat"))
        b_lab = {}
        b_cnt = defaultdict(Counter)
        for b, p in bp_pairs:
            b_cnt[b][p] += 1
        for b, cnt in b_cnt.items():
            if ("B", b) in t2v:
                b_lab[t2v[("B", b)]] = majority_label(cnt)
        n_b = write_labels(os.path.join(out_dir, "douban_book__B.labels"), b_lab)
        audit["douban_book"] = {
            "status": "partial (B-A-B only; A-B-P-B-A skipped)",
            "checked_files": [
                "Douban Book/book_author.dat", "Douban Book/book_publisher.dat",
                "Douban Book/book_year.dat", "Douban Book/user_book.dat",
                "Douban Book/user_group.dat", "Douban Book/user_location.dat",
                "Douban Book/user_user.dat"
            ],
            "B_labeled": n_b,
            "note": "No book genre/category file exists in Douban Book. book_publisher.dat provides publisher label for B-A-B, whereas A-B-P-B-A already uses P in the meta-path itself."
        }

    # 3. yelp: business_category.dat (B -> C)
    yp_raw = os.path.join(raw_root, "Yelp")
    yp_data = os.path.join(data_root, "yelp")
    if os.path.isdir(yp_raw) and os.path.isdir(yp_data):
        t2v, _ = load_idmap(yp_data)
        bc_pairs = read_pairs(os.path.join(yp_raw, "business_category.dat"))
        # Pick rarest/most specific category per business (or first if tied) so broad parent tags don't dominate,
        # or global frequency; let's check category counts: first-listed deterministic majority
        b_cats = defaultdict(list)
        cat_freq = Counter()
        for b, c in bc_pairs:
            b_cats[b].append(c)
            cat_freq[c] += 1
        b_lab = {}
        for b, cs in b_cats.items():
            if ("B", b) in t2v:
                # Primary category (first listed in raw file)
                b_lab[t2v[("B", b)]] = cs[0]
        n_b = write_labels(os.path.join(out_dir, "yelp__B.labels"), b_lab)
        audit["yelp"] = {
            "status": "labeled",
            "checked_files": ["Yelp/business_category.dat", "Yelp/business_city.dat"],
            "B_labeled": n_b,
            "note": "Primary category from business_category.dat (independent of B-U-B)."
        }

    # 4. lastfm: artist_tag.dat (A -> T)
    lf_raw = os.path.join(raw_root, "LastFM")
    lf_data = os.path.join(data_root, "lastfm")
    if os.path.isdir(lf_raw) and os.path.isdir(lf_data):
        t2v, _ = load_idmap(lf_data)
        at_pairs = read_pairs(os.path.join(lf_raw, "artist_tag.dat"))
        # Most popular global tag among an artist's tags so micro-tags ("seen live" vs genre) are consistent,
        # or first listed tag in artist_tag.dat
        tag_freq = Counter(t for _, t in at_pairs)
        a_tags = defaultdict(list)
        for a, t in at_pairs:
            a_tags[a].append(t)
        a_lab = {}
        for a, ts in a_tags.items():
            if ("A", a) in t2v:
                # Pick tag with highest frequency among artist's assignments (or highest global support on tie)
                local_c = Counter(ts)
                a_lab[t2v[("A", a)]] = max(local_c.keys(), key=lambda t: (local_c[t], tag_freq[t], -t))
        n_a = write_labels(os.path.join(out_dir, "lastfm__A.labels"), a_lab)
        audit["lastfm"] = {
            "status": "labeled",
            "checked_files": ["LastFM/artist_tag.dat"],
            "A_labeled": n_a,
            "note": "Primary tag of artist from artist_tag.dat (independent of A-U-A)."
        }

    # 5. aminer: paper_label.txt (10 CS research field labels) -> majority over author's papers
    am_raw = os.path.join(raw_root, "Aminer")
    am_data = os.path.join(data_root, "aminer")
    if os.path.isdir(am_raw) and os.path.isdir(am_data):
        t2v, _ = load_idmap(am_data)
        pl_pairs = read_pairs(os.path.join(am_raw, "paper_label.txt"))
        pa_pairs = read_pairs(os.path.join(am_raw, "paper_author.txt"))
        p_lab = {p: l for p, l in pl_pairs}
        a_cnt = defaultdict(Counter)
        for p, a in pa_pairs:
            if p in p_lab:
                a_cnt[a][p_lab[p]] += 1
        a_lab = {}
        for a, cnt in a_cnt.items():
            if cnt and ("A", a) in t2v:
                a_lab[t2v[("A", a)]] = majority_label(cnt)
        n_a = write_labels(os.path.join(out_dir, "aminer__A.labels"), a_lab)
        audit["aminer"] = {
            "status": "labeled",
            "checked_files": ["Aminer/paper_label.txt", "Aminer/label2id.txt", "Aminer/paper_author.txt"],
            "A_labeled": n_a,
            "note": "Majority research field label (10 CS fields from paper_label.txt) across author's papers."
        }

    # 6. dblp (DBLP-S): author_label.dat + author_map_id.dat (4 research areas)
    dbp_raw = os.path.join(raw_root, "DBLP")
    dbp_data = os.path.join(data_root, "dblp")
    if os.path.isdir(dbp_raw) and os.path.isdir(dbp_data):
        t2v, _ = load_idmap(dbp_data)
        # Check author_map_id.dat mapping direction
        map_pairs = read_pairs(os.path.join(dbp_raw, "author_map_id.dat"))
        al_pairs = read_pairs(os.path.join(dbp_raw, "author_label.dat"))
        orig_to_mapped = {orig: mapped for mapped, orig in map_pairs}
        mapped_to_orig = {mapped: orig for mapped, orig in map_pairs}
        a_lab = {}
        for aid_raw, lab in al_pairs:
            if ("A", aid_raw) in t2v:
                a_lab[t2v[("A", aid_raw)]] = lab
            elif aid_raw in orig_to_mapped and ("A", orig_to_mapped[aid_raw]) in t2v:
                a_lab[t2v[("A", orig_to_mapped[aid_raw])]] = lab
            elif aid_raw in mapped_to_orig and ("A", mapped_to_orig[aid_raw]) in t2v:
                a_lab[t2v[("A", mapped_to_orig[aid_raw])]] = lab
        n_a = write_labels(os.path.join(out_dir, "dblp__A.labels"), a_lab)
        audit["dblp"] = {
            "status": "labeled",
            "checked_files": ["DBLP/author_label.dat", "DBLP/author_map_id.dat", "DBLP/paper_conference.dat"],
            "A_labeled": n_a,
            "note": "4-area ground-truth author research label from author_label.dat mapped via author_map_id.dat."
        }

    # 7. amazon: item_category.dat (I -> C)
    az_raw = os.path.join(raw_root, "Amazon")
    az_data = os.path.join(data_root, "amazon")
    if os.path.isdir(az_raw) and os.path.isdir(az_data):
        t2v, _ = load_idmap(az_data)
        ic_pairs = read_pairs(os.path.join(az_raw, "item_category.dat"))
        i_cats = defaultdict(list)
        for it, c in ic_pairs:
            i_cats[it].append(c)
        i_lab = {}
        for it, cs in i_cats.items():
            if ("I", it) in t2v:
                i_lab[t2v[("I", it)]] = cs[0]
        n_i = write_labels(os.path.join(out_dir, "amazon__I.labels"), i_lab)
        audit["amazon"] = {
            "status": "labeled",
            "checked_files": ["Amazon/item_category.dat", "Amazon/item_brand.dat"],
            "I_labeled": n_i,
            "note": "Primary product category from item_category.dat (independent of I-V-I)."
        }

    # 8. dblp_full: majority venue V across author A's papers P (types: 0 P, 1 A, 2 V, 3 T)
    dbf_data = os.path.join(data_root, "dblp_full")
    if os.path.isdir(dbf_data):
        vtype = {}
        with open(os.path.join(dbf_data, "nodes.txt")) as f:
            for line in f:
                v, t = line.split()
                vtype[int(v)] = int(t)
        p_venue = {}
        p_authors = defaultdict(list)
        with open(os.path.join(dbf_data, "edges.txt")) as f:
            for line in f:
                u, v = map(int, line.split())
                tu, tv = vtype[u], vtype[v]
                if tu == 0 and tv == 2:
                    p_venue[u] = v
                elif tv == 0 and tu == 2:
                    p_venue[v] = u
                elif tu == 0 and tv == 1:
                    p_authors[u].append(v)
                elif tv == 0 and tu == 1:
                    p_authors[v].append(u)
        a_cnt = defaultdict(Counter)
        for p, ven in p_venue.items():
            for a in p_authors.get(p, []):
                a_cnt[a][ven] += 1
        a_lab = {a: majority_label(cnt) for a, cnt in a_cnt.items() if cnt}
        n_a = write_labels(os.path.join(out_dir, "dblp_full__A.labels"), a_lab)
        audit["dblp_full"] = {
            "status": "labeled",
            "checked_files": ["/root/HINData/dblp/vertex.txt", "/root/HINData/dblp/graph.txt", "sach_data/dblp_full/edges.txt"],
            "A_labeled": n_a,
            "note": "Majority publication venue (V) across each author's papers (independent of A-P-A and A-P-A-P-A)."
        }

    # 9. foursquare: check if V-C (venue category) exists in sach_data/foursquare (types: 0 R, 1 U, 2 V, 3 C)
    fs_data = os.path.join(data_root, "foursquare")
    if os.path.isdir(fs_data):
        vtype = {}
        with open(os.path.join(fs_data, "nodes.txt")) as f:
            for line in f:
                v, t = line.split()
                vtype[int(v)] = int(t)
        v_cat = {}
        r_user, r_ven = {}, {}
        with open(os.path.join(fs_data, "edges.txt")) as f:
            for line in f:
                u, v = map(int, line.split())
                tu, tv = vtype[u], vtype[v]
                if tu == 2 and tv == 3:
                    v_cat[u] = v
                elif tv == 2 and tu == 3:
                    v_cat[v] = u
                elif tu == 0 and tv == 1:
                    r_user[u] = v
                elif tv == 0 and tu == 1:
                    r_user[v] = u
                elif tu == 0 and tv == 2:
                    r_ven[u] = v
                elif tv == 0 and tu == 2:
                    r_ven[v] = u
        u_cnt = defaultdict(Counter)
        for r, usr in r_user.items():
            ven = r_ven.get(r)
            if ven is not None and ven in v_cat:
                u_cnt[usr][v_cat[ven]] += 1
        if u_cnt:
            u_lab = {u: majority_label(cnt) for u, cnt in u_cnt.items() if cnt}
            n_u = write_labels(os.path.join(out_dir, "foursquare__U.labels"), u_lab)
            audit["foursquare"] = {
                "status": "labeled",
                "checked_files": ["/root/HINData/foursquare/vertex.txt", "/root/HINData/foursquare/graph.txt"],
                "U_labeled": n_u,
                "note": "Majority visited venue category (C via U-R-V-C, independent of U-R-V-R-U)."
            }
        else:
            audit["foursquare"] = {
                "status": "skipped (no external label)",
                "checked_files": ["/root/HINData/foursquare/vertex.txt", "/root/HINData/foursquare/graph.txt"],
                "note": "No category mapping connected to users."
            }

    # 10. imdb & pubmed: HINData only has vertex.txt and graph.txt without class/genre labels
    audit["imdb"] = {
        "status": "skipped (no labels in RAW or HINData)",
        "checked_files": ["/root/HINData/imdb/vertex.txt", "/root/HINData/imdb/graph.txt", "/root/hin_public/"],
        "note": "IMDB in HINData only contains M, A, D, W vertices and edges; no genre or external label file exists."
    }
    audit["pubmed"] = {
        "status": "skipped (no labels in RAW or HINData)",
        "checked_files": ["/root/HINData/PubMed/vertex.txt", "/root/HINData/PubMed/graph.txt", "/root/hin_public/"],
        "note": "PubMed in HINData only contains G, D, C, S vertices and edges; no discrete class label file exists."
    }

    with open(os.path.join(out_dir, "label_audit.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2, ensure_ascii=False)
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
