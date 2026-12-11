use crossbeam_channel::{bounded, Receiver, Sender};
use memchr::memmem;
use serde::Serialize;
use std::env;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::process;
use std::thread;

#[derive(Serialize)]
struct GeneNameEntry {
    gene_type: String,
    value: String,
}

#[derive(Serialize)]
struct DbReference {
    db_type: String,
    id: String,
}

#[derive(Serialize)]
struct RecordOut {
    dataset: &'static str,
    accessions: Vec<String>,
    entry_names: Vec<String>,
    gene_names: Vec<GeneNameEntry>,
    db_references: Vec<DbReference>,
}

struct ChunkTask {
    seq: usize,
    data: Vec<u8>,
}

struct ChunkResult {
    seq: usize,
    jsonl_bytes: Vec<u8>,
}

const GN_KEYS: [&str; 4] = ["Name=", "Synonyms=", "OrderedLocusNames=", "ORFNames="];

fn should_skip_line_bytes(line: &[u8]) -> bool {
    if line.len() < 5 {
        return false;
    }
    matches!(
        &line[..5],
        b"FT   "
            | b"CC   "
            | b"SQ   "
            | b"RN   "
            | b"RP   "
            | b"RX   "
            | b"RG   "
            | b"RA   "
            | b"RT   "
            | b"RL   "
            | b"DT   "
            | b"DE   "
            | b"OS   "
            | b"OG   "
            | b"OX   "
            | b"OH   "
            | b"PE   "
    )
}

fn strip_evidence_tail(s: &str) -> &str {
    let trimmed = s.trim();
    if let Some(open_idx) = trimmed.rfind('{') {
        if trimmed[open_idx..].ends_with('}') {
            let before = &trimmed[..open_idx];
            if !before.contains('{') && !before.contains('}') {
                return before.trim_end();
            }
        }
    }
    trimmed
}

fn split_top_level_commas(s: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut paren_depth: usize = 0;
    let mut start = 0;

    for (idx, ch) in s.char_indices() {
        match ch {
            '(' => paren_depth += 1,
            ')' => paren_depth = paren_depth.saturating_sub(1),
            ',' if paren_depth == 0 => {
                parts.push(&s[start..idx]);
                start = idx + ch.len_utf8();
            }
            _ => {}
        }
    }
    parts.push(&s[start..]);
    parts
}

fn parse_gene_names(gn_text: &str) -> Vec<GeneNameEntry> {
    if gn_text.is_empty() || !GN_KEYS.iter().any(|k| gn_text.contains(k)) {
        return Vec::new();
    }

    let mut out = Vec::new();
    let mut rest = gn_text;

    while !rest.is_empty() {
        let mut best_pos: Option<(usize, &str)> = None;
        for &key in &GN_KEYS {
            if let Some(pos) = rest.find(key) {
                let valid_boundary = if pos == 0 {
                    true
                } else {
                    rest[..pos]
                        .chars()
                        .next_back()
                        .map(|c| !(c.is_alphanumeric() || c == '_'))
                        .unwrap_or(true)
                };
                if valid_boundary {
                    match best_pos {
                        None => best_pos = Some((pos, key)),
                        Some((cur_pos, _)) if pos < cur_pos => best_pos = Some((pos, key)),
                        _ => {}
                    }
                }
            }
        }

        let Some((pos, key)) = best_pos else {
            break;
        };

        let gtype = &key[..key.len() - 1];
        let after_eq = &rest[pos + key.len()..];
        let (raw_vals, next_rest) = match after_eq.find(';') {
            Some(semi_idx) => (&after_eq[..semi_idx], &after_eq[semi_idx + 1..]),
            None => (after_eq, ""),
        };

        for part in split_top_level_commas(raw_vals) {
            let clean = strip_evidence_tail(part);
            if !clean.is_empty() {
                out.push(GeneNameEntry {
                    gene_type: gtype.to_string(),
                    value: clean.to_string(),
                });
            }
        }

        rest = next_rest;
    }

    out
}

fn infer_dataset(id_line: &str, kw_text: &str) -> &'static str {
    let upper_id = id_line.to_ascii_uppercase();
    if upper_id.contains("UNREVIEWED")
        || upper_id.contains("TREMBL")
        || upper_id.contains("PRELIMINARY")
    {
        return "TrEMBL";
    }
    if upper_id.contains("REVIEWED") || upper_id.contains("SWISS-PROT") {
        return "Swiss-Prot";
    }

    if kw_text.to_ascii_lowercase().contains("reference proteome") {
        return "TrEMBL";
    }
    "Swiss-Prot"
}

fn process_chunk(raw_block: &[u8]) -> Vec<u8> {
    let text = String::from_utf8_lossy(raw_block);
    let mut out_buf: Vec<u8> = Vec::with_capacity(raw_block.len() / 2);

    let mut id_line = String::new();
    let mut entry_name = String::new();
    let mut accessions: Vec<String> = Vec::new();
    let mut gn_parts: Vec<String> = Vec::new();
    let mut kw_parts: Vec<String> = Vec::new();
    let mut db_references: Vec<DbReference> = Vec::new();

    let finalize_record = |id_line: &mut String,
                           entry_name: &mut String,
                           accessions: &mut Vec<String>,
                           gn_parts: &mut Vec<String>,
                           kw_parts: &mut Vec<String>,
                           db_references: &mut Vec<DbReference>,
                           out_buf: &mut Vec<u8>| {
        if !accessions.is_empty() {
            let kw_joined = kw_parts.join(" ");
            let gn_joined = gn_parts.join(" ");
            let rec = RecordOut {
                dataset: infer_dataset(id_line, &kw_joined),
                accessions: std::mem::take(accessions),
                entry_names: if entry_name.is_empty() {
                    Vec::new()
                } else {
                    vec![std::mem::take(entry_name)]
                },
                gene_names: parse_gene_names(&gn_joined),
                db_references: std::mem::take(db_references),
            };
            if serde_json::to_writer(&mut *out_buf, &rec).is_ok() {
                out_buf.push(b'\n');
            }
        }

        id_line.clear();
        entry_name.clear();
        accessions.clear();
        gn_parts.clear();
        kw_parts.clear();
        db_references.clear();
    };

    for line in text.lines() {
        if line.starts_with("//") {
            finalize_record(
                &mut id_line,
                &mut entry_name,
                &mut accessions,
                &mut gn_parts,
                &mut kw_parts,
                &mut db_references,
                &mut out_buf,
            );
            continue;
        }

        if line.len() < 5 {
            continue;
        }

        let code = &line[..2];
        if !matches!(code, "ID" | "AC" | "GN" | "KW" | "DR") {
            continue;
        }

        let val = line[5..].trim_end_matches(&['\r', '\n'][..]);

        match code {
            "ID" => {
                id_line.clear();
                id_line.push_str(val);
                let first_tok = val.split_whitespace().next().unwrap_or("");
                entry_name = first_tok.trim_end_matches(';').trim().to_string();
            }
            "AC" => {
                for acc in val.split(';') {
                    let acc = acc.trim();
                    if !acc.is_empty() {
                        accessions.push(acc.to_string());
                    }
                }
            }
            "GN" => {
                if !val.is_empty() {
                    if gn_parts.is_empty() {
                        gn_parts.push(val.to_string());
                    } else {
                        let last = gn_parts.last_mut().unwrap();
                        last.push(' ');
                        last.push_str(val);
                    }
                }
            }
            "KW" => {
                if !val.is_empty() {
                    if kw_parts.is_empty() {
                        kw_parts.push(val.to_string());
                    } else {
                        let last = kw_parts.last_mut().unwrap();
                        last.push(' ');
                        last.push_str(val);
                    }
                }
            }
            "DR" => {
                let mut iter = val.splitn(3, ';');
                if let (Some(db_type_raw), Some(db_id_raw)) = (iter.next(), iter.next()) {
                    let db_type = db_type_raw.trim();
                    let db_id = db_id_raw.trim();
                    if !db_type.is_empty()
                        && !db_id.is_empty()
                        && !db_type.to_ascii_lowercase().contains("copyright")
                    {
                        db_references.push(DbReference {
                            db_type: db_type.to_string(),
                            id: db_id.to_string(),
                        });
                    }
                }
            }
            _ => {}
        }
    }

    if !accessions.is_empty() || !entry_name.is_empty() {
        finalize_record(
            &mut id_line,
            &mut entry_name,
            &mut accessions,
            &mut gn_parts,
            &mut kw_parts,
            &mut db_references,
            &mut out_buf,
        );
    }

    out_buf
}

fn stream_chunks<R: Read>(
    reader: &mut R,
    records_per_chunk: usize,
    task_tx: &Sender<ChunkTask>,
) -> io::Result<()> {
    let mut read_buf = vec![0u8; 4 * 1024 * 1024];
    let mut leftover: Vec<u8> = Vec::with_capacity(8 * 1024 * 1024);
    let mut chunk_buf: Vec<u8> = Vec::with_capacity(16 * 1024 * 1024);
    let mut record_count: usize = 0;
    let mut seq: usize = 0;

    let marker = b"//";
    let finder = memmem::Finder::new(marker);

    loop {
        let n = reader.read(&mut read_buf)?;
        if n == 0 {
            break;
        }
        leftover.extend_from_slice(&read_buf[..n]);

        let mut line_start = 0;
        while let Some(nl_offset) = memchr::memchr(b'\n', &leftover[line_start..]) {
            let line_end = line_start + nl_offset + 1;
            let line = &leftover[line_start..line_end];
            line_start = line_end;

            if should_skip_line_bytes(line) {
                continue;
            }

            chunk_buf.extend_from_slice(line);

            let mut line_trimmed = line;
            if line_trimmed.last() == Some(&b'\n') {
                line_trimmed = &line_trimmed[..line_trimmed.len() - 1];
            }
            if line_trimmed.last() == Some(&b'\r') {
                line_trimmed = &line_trimmed[..line_trimmed.len() - 1];
            }

            if finder.find(line_trimmed) == Some(0) {
                record_count += 1;
                if record_count >= records_per_chunk {
                    let payload = std::mem::replace(
                        &mut chunk_buf,
                        Vec::with_capacity(16 * 1024 * 1024),
                    );
                    if task_tx
                        .send(ChunkTask {
                            seq,
                            data: payload,
                        })
                        .is_err()
                    {
                        return Ok(());
                    }
                    seq += 1;
                    record_count = 0;
                }
            }
        }

        if line_start > 0 {
            leftover.drain(..line_start);
        }
    }

    if !leftover.is_empty() {
        if !should_skip_line_bytes(&leftover) {
            chunk_buf.extend_from_slice(&leftover);
        }
        leftover.clear();
    }

    if !chunk_buf.is_empty() {
        let _ = task_tx.send(ChunkTask {
            seq,
            data: chunk_buf,
        });
    }

    Ok(())
}

fn writer_loop(
    res_rx: Receiver<ChunkResult>,
    output_path: &str,
) -> io::Result<()> {
    let out_file = File::create(output_path)?;
    let mut writer = BufWriter::with_capacity(16 * 1024 * 1024, out_file);

    let mut next_seq: usize = 0;
    let mut pending: std::collections::BTreeMap<usize, Vec<u8>> = std::collections::BTreeMap::new();

    for res in res_rx {
        pending.insert(res.seq, res.jsonl_bytes);
        while let Some(bytes) = pending.remove(&next_seq) {
            if !bytes.is_empty() {
                writer.write_all(&bytes)?;
            }
            next_seq += 1;
        }
    }

    for (_, bytes) in pending {
        if !bytes.is_empty() {
            writer.write_all(&bytes)?;
        }
    }

    writer.flush()?;
    Ok(())
}

fn parse_args() -> Result<(String, String, usize, usize), String> {
    let args: Vec<String> = env::args().skip(1).collect();
    let mut positional: Vec<String> = Vec::new();
    let mut workers: usize = thread::available_parallelism()
        .map(|n| n.get().min(8))
        .unwrap_or(4);
    let mut chunk_records: usize = 15000;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--workers" => {
                i += 1;
                let val = args.get(i).ok_or("--workers requires a value")?;
                workers = val
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --workers value: {val}"))?
                    .max(1);
            }
            "--chunk-records" => {
                i += 1;
                let val = args.get(i).ok_or("--chunk-records requires a value")?;
                chunk_records = val
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --chunk-records value: {val}"))?
                    .max(1);
            }
            flag if flag.starts_with("--workers=") => {
                let val = &flag["--workers=".len()..];
                workers = val
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --workers value: {val}"))?
                    .max(1);
            }
            flag if flag.starts_with("--chunk-records=") => {
                let val = &flag["--chunk-records=".len()..];
                chunk_records = val
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --chunk-records value: {val}"))?
                    .max(1);
            }
            other if other.starts_with('-') && other != "-" => {
                return Err(format!("Unknown option: {other}"));
            }
            other => positional.push(other.to_string()),
        }
        i += 1;
    }

    if positional.len() != 2 {
        return Err(
            "Usage: uniprot_dat2jsonl <input_path|-> <output_path> [--workers N] [--chunk-records M]"
                .to_string(),
        );
    }

    Ok((
        positional[0].clone(),
        positional[1].clone(),
        workers,
        chunk_records,
    ))
}

fn main() {
    let (input_path, output_path, workers, chunk_records) = match parse_args() {
        Ok(cfg) => cfg,
        Err(msg) => {
            eprintln!("{msg}");
            process::exit(2);
        }
    };

    let bound = (workers * 2).max(4);
    let (task_tx, task_rx) = bounded::<ChunkTask>(bound);
    let (res_tx, res_rx) = bounded::<ChunkResult>(bound);

    let writer_handle = thread::spawn(move || writer_loop(res_rx, &output_path));

    let mut worker_handles = Vec::with_capacity(workers);
    for _ in 0..workers {
        let rx = task_rx.clone();
        let tx = res_tx.clone();
        worker_handles.push(thread::spawn(move || {
            for task in rx {
                let jsonl_bytes = process_chunk(&task.data);
                let _ = tx.send(ChunkResult {
                    seq: task.seq,
                    jsonl_bytes,
                });
            }
        }));
    }
    drop(task_rx);
    drop(res_tx);

    let read_res = if input_path == "-" {
        let stdin = io::stdin();
        let mut reader = BufReader::with_capacity(8 * 1024 * 1024, stdin.lock());
        stream_chunks(&mut reader, chunk_records, &task_tx)
    } else {
        match File::open(&input_path) {
            Ok(file) => {
                let mut reader = BufReader::with_capacity(8 * 1024 * 1024, file);
                stream_chunks(&mut reader, chunk_records, &task_tx)
            }
            Err(e) => Err(e),
        }
    };
    drop(task_tx);

    if let Err(e) = read_res {
        eprintln!("Error reading input: {e}");
        process::exit(1);
    }

    for h in worker_handles {
        let _ = h.join();
    }

    match writer_handle.join() {
        Ok(Ok(())) => {}
        Ok(Err(e)) => {
            eprintln!("Error writing output: {e}");
            process::exit(1);
        }
        Err(_) => {
            eprintln!("Writer thread panicked");
            process::exit(1);
        }
    }
}