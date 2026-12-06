import json, urllib.request
def get(u): return json.load(urllib.request.urlopen(u))
for pid in ['4W9N', '4W82', '1ZSY', '7AYB']:
    e = get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}')
    ids = e.get('rcsb_entry_container_identifiers', {})
    print(pid, '|', e['struct']['title'][:85], '| res', e['rcsb_entry_info'].get('resolution_combined'))
    for pe in ids.get('polymer_entity_ids', []) or []:
        p = get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{pe}')
        org = [o.get('ncbi_scientific_name') for o in (p.get('rcsb_entity_source_organism') or [])]
        print('  polymer', pe, '| organism', org)
    for ne in ids.get('non_polymer_entity_ids', []) or []:
        n = get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{ne}')
        print('  ligand', n.get('pdbx_entity_nonpoly', {}).get('comp_id'), '|', n.get('pdbx_entity_nonpoly', {}).get('name'))
