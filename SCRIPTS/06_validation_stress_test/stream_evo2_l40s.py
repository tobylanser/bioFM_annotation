import sys
import os
import argparse
from pathlib import Path
import numpy as np
import torch
import torch.nn as nn
from tqdm import tqdm
import json
import csv
from transformers import AutoModel
import pyfaidx

# ==============================================================================
# PART 1: DIRECT VORTEX MODEL INITIALIZATION
# ==============================================================================

# Internal imports from the vortex engine underlying Evo2
try:
    from vortex.model.model import StripedHyena
    from vortex.model.tokenizer import CharLevelTokenizer
    from vortex.model.utils import dotdict
except ImportError:
    # If not in path, try adding the site-packages
    sys.path.append("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/evo2_user_libs_v2/lib/python3.10/site-packages")
    from vortex.model.model import StripedHyena
    from vortex.model.tokenizer import CharLevelTokenizer
    from vortex.model.utils import dotdict

# Full 7B-1M configuration for StripedHyena.
# This mirrors the official Arc `evo2-7b-1m.yml` release config, with two
# pragmatic inference fallbacks for this deployment:
# - `use_fp8_input_projections=False` because we are not relying on
#   Transformer Engine for the 7B run.
# - `use_flash_attn=False` because this path is intended to stay runnable in
#   the existing lightweight containerized setup.
EVO2_7B_CONFIG = {
    "model_name": "shc-evo2-7b-8k-2T-v2",
    "vocab_size": 512,
    "hidden_size": 4096,
    "num_filters": 4096,
    "hcl_layer_idxs": [2,6,9,13,16,20,23,27,30],
    "hcm_layer_idxs": [1,5,8,12,15,19,22,26,29],
    "hcs_layer_idxs": [0,4,7,11,14,18,21,25,28],
    "attn_layer_idxs": [3,10,17,24,31],
    "hcm_filter_length": 128,
    "hcl_filter_groups": 4096,
    "hcm_filter_groups": 256,
    "hcs_filter_groups": 256,
    "hcs_filter_length": 7,
    "num_layers": 32,
    "short_filter_length": 3,
    "num_attention_heads": 32,
    "short_filter_bias": False,
    "mlp_init_method": "torch.nn.init.zeros_",
    "mlp_output_init_method": "torch.nn.init.zeros_",
    "eps": 0.000001,
    "state_size": 16,
    "rotary_emb_base": 10000,
    "rotary_emb_scaling_factor": 128,
    "use_interpolated_rotary_pos_emb": True,
    "make_vocab_size_divisible_by": 8,
    "inner_size_multiple_of": 16,
    "inner_mlp_size": 11264,
    "log_intermediate_values": False,
    "proj_groups": 1,
    "hyena_filter_groups": 1,
    "column_split_hyena": False,
    "column_split": True,
    "interleave": True,
    "evo2_style_activations": True,
    "model_parallel_size": 1,
    "pipe_parallel_size": 1,
    "tie_embeddings": True,
    "mha_out_proj_bias": True,
    "hyena_out_proj_bias": True,
    "hyena_flip_x1x2": False,
    "qkv_proj_bias": False,
    "use_fp8_input_projections": False,
    "max_seqlen": 1048576,
    "max_batch_size": 1,
    "final_norm": True,
    "use_flash_attn": False,
    "use_flash_rmsnorm": False,
    "use_flash_depthwise": False,
    "use_flashfft": False,
    "use_laughing_hyena": False,
    "inference_mode": True,
    "tokenizer_type": "CharLevelTokenizer",
    "prefill_style": "fft",
    "mlp_activation": "gelu",
    "print_activations": False
}

def load_evo2_direct(model_path, device):
    abs_path = os.path.abspath(model_path)
    weights_path = os.path.join(abs_path, "evo2_7b.pt")
    if not os.path.exists(weights_path):
        weights_path = os.path.join(abs_path, "pytorch_model.bin")
    
    if not os.path.exists(weights_path):
        raise FileNotFoundError(f"Weights not found at {weights_path}")
        
    config = dotdict(EVO2_7B_CONFIG)
    model = StripedHyena(config)
    
    print(f"FORCED LOADING: Weights from {weights_path} (weights_only=False)")
    checkpoint = torch.load(weights_path, map_location='cpu', weights_only=False)
    
    if 'model' in checkpoint: 
         state_dict = checkpoint['model']
    elif 'state_dict' in checkpoint:
         state_dict = checkpoint['state_dict']
    else:
         state_dict = checkpoint
    
    first_key = next(iter(state_dict.keys()))
    if first_key.startswith('model.'):
         state_dict = {k[6:]: v for k, v in state_dict.items()}
    elif first_key.startswith('generator.'):
         state_dict = {k[10:]: v for k, v in state_dict.items()}
    
    model.load_state_dict(state_dict, strict=False)
    
    # Cast to bfloat16 for TransformerEngine compatibility on L40S/H100
    print("Casting model to bfloat16...")
    model.to(device=device, dtype=torch.bfloat16)
    model.eval()
    
    tokenizer = CharLevelTokenizer(512)
    return model, tokenizer

# ==============================================================================
# PART 2: HELPERS
# ==============================================================================

def load_classifier(device):
    print("Loading exon classifier (schmojo/evo2-exon-classifier)...")
    try:
        model = AutoModel.from_pretrained("schmojo/evo2-exon-classifier", trust_remote_code=True).to(device)
        model.eval()
        return model
    except Exception as e:
        print(f"Error loading classifier: {e}")
        return None

def write_gff_header(writer, contig_id, length):
    writer.writerow(["##gff-version 3"])
    writer.writerow([f"##sequence-region {contig_id} 1 {length}"])

def write_gff_entry(writer, contig, start, end, score, strand):
    writer.writerow([
        contig, "Evo2_Stream", "exon", start + 1, end + 1, f"{score:.4f}", strand, ".", f"ID=exon_{start};Score={score:.4f}"
    ])

def post_process_exons(exons, gap_threshold=20, slop_start=25, slop_end=50, contig_len=0):
    if not exons: return []
    final_exons = []
    for strand in ["+", "-"]:
        s_exons = sorted([e for e in exons if e[3] == strand], key=lambda x: x[0])
        if not s_exons: continue
        merged = []
        curr = list(s_exons[0])
        for next_e in s_exons[1:]:
            if next_e[0] - curr[1] < gap_threshold:
                curr[1] = max(curr[1], next_e[1])
                curr[2] = max(curr[2], next_e[2])
            else:
                merged.append(tuple(curr))
                curr = list(next_e)
        merged.append(tuple(curr))
        for s_p, e_p, sc_v, str_v in merged:
            new_start = max(0, s_p - slop_start)
            new_end = min(contig_len - 1, e_p + slop_end)
            final_exons.append((new_start, new_end, sc_v, str_v))
    return sorted(final_exons, key=lambda x: x[0])

# ==============================================================================
# PART 3: MAIN LOGIC
# ==============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--model-path", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--contig-list")
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--phylo-tag", default="|D__ANIMALIA;P__CHORDATA;C__HYPEROARTIA;O__PETROMYZONTIFORMES;F__PETROMYZONTIDAE;G__PETROMYZON;S__PETROMYZON MARINUS|")
    args = parser.parse_args()

    device = 'cuda:0'
    if not torch.cuda.is_available():
        raise SystemExit("CUDA is not available inside the Evo2 job environment.")
    
    # 1. Setup and Load Evo2
    print(f"Loading Evo2 directly from {args.model_path}...")
    try:
        model, tokenizer = load_evo2_direct(args.model_path, device)
        print("Generator loaded.")
    except Exception as e:
        print(f"Generator load failed: {e}")
        raise SystemExit(1)

    # 2. Load Classifier
    classifier = load_classifier(device)
    if classifier is None:
        raise SystemExit(1)

    # 3. Process Genome
    genome = pyfaidx.Fasta(args.fasta)
    if args.contig_list:
        with open(args.contig_list) as handle:
            requested = [line.strip() for line in handle if line.strip()]
        all_contigs = set(genome.keys())
        missing = [c for c in requested if c not in all_contigs]
        if missing:
            preview = ", ".join(missing[:5])
            raise SystemExit(f"Contigs not found in FASTA: {preview}")
        my_contigs = requested
        print(f"Contig-list mode: Processing {len(my_contigs)} contigs from {args.contig_list}.")
    else:
        all_contigs = list(genome.keys())
        my_contigs = [c for i, c in enumerate(all_contigs) if i % args.num_shards == args.shard_id]
        print(f"Worker {args.shard_id}: Processing {len(my_contigs)} contigs.")

    PHYLO_TAG = args.phylo_tag
    CHUNK_SIZE = 8192
    TAG_LEN = len(PHYLO_TAG)
    SEQ_LEN = CHUNK_SIZE - TAG_LEN
    OVERLAP = 100
    STEP = SEQ_LEN - OVERLAP

    os.makedirs(args.output_dir, exist_ok=True)

    # Embedding Extraction Hook Setup
    embeddings = {}
    def hook_fn(name):
        def hook(module, input, output):
             if isinstance(output, tuple):
                 output = output[0]
             embeddings[name] = output.detach()
        return hook

    # Register hook on block 26
    layer_name = 'blocks.26'
    target_layer = dict(model.named_modules())[layer_name]
    handle = target_layer.register_forward_hook(hook_fn(layer_name))

    for contig_name in my_contigs:
        contig_seq = genome[contig_name]
        contig_len = len(contig_seq)
        gff_path = Path(args.output_dir) / f"{contig_name}_evo2.gff3"
        if gff_path.exists():
            print(f"Skipping {contig_name}")
            continue

        print(f"Streaming {contig_name} ({contig_len} bp)...")
        all_predicted_exons = []
        in_exon = {"+": False, "-": False}
        exon_start = {"+": 0, "-": 0}
        exon_scores = {"+": [], "-": []}
            
        for start_pos in tqdm(range(0, contig_len, STEP), leave=False):
            end_pos = min(start_pos + SEQ_LEN, contig_len)
            seq_fwd = str(contig_seq[start_pos:end_pos]).upper().replace('N', 'A')
            prompt_fwd = PHYLO_TAG + seq_fwd
            ids_fwd = torch.tensor(tokenizer.tokenize(prompt_fwd), dtype=torch.int).unsqueeze(0).to(device)
            
            seq_rev = str(-contig_seq[start_pos:end_pos]).upper().replace('N', 'A')
            prompt_rev = PHYLO_TAG + seq_rev
            ids_rev = torch.tensor(tokenizer.tokenize(prompt_rev), dtype=torch.int).unsqueeze(0).to(device)

            with torch.no_grad():
                # Use autocast to handle bfloat16 inference
                with torch.amp.autocast(device_type="cuda", dtype=torch.bfloat16):
                    # Forward pass - hooks will populate 'embeddings'
                    _ = model(ids_fwd)
                    emb_fwd = embeddings[layer_name].float().squeeze(0)[TAG_LEN:]
                    
                    _ = model(ids_rev)
                    emb_rev = embeddings[layer_name].float().squeeze(0)[TAG_LEN:]

            concat_fwd = torch.cat([emb_fwd, emb_rev], dim=1)
            concat_rev = torch.cat([emb_rev, emb_fwd], dim=1)
            
            with torch.no_grad():
                probs_fwd = classifier(concat_fwd.unsqueeze(1))['logits'].squeeze().cpu().numpy()
                probs_rev = classifier(concat_rev.unsqueeze(1))['logits'].squeeze().cpu().numpy()

            if probs_fwd.ndim == 0: probs_fwd = np.array([probs_fwd])
            if probs_rev.ndim == 0: probs_rev = np.array([probs_rev])
            
            for i in range(len(probs_fwd)):
                gbp = start_pos + i
                for s, p in [("+", probs_fwd[i]), ("-", probs_rev[i])]:
                    if p >= args.threshold:
                        if not in_exon[s]:
                            in_exon[s] = True
                            exon_start[s] = gbp
                            exon_scores[s] = [p]
                        else:
                            exon_scores[s].append(p)
                    else:
                        if in_exon[s]:
                            in_exon[s] = False
                            all_predicted_exons.append((exon_start[s], gbp-1, np.mean(exon_scores[s]), s))
                            exon_scores[s] = []
            del ids_fwd, ids_rev, emb_fwd, emb_rev, concat_fwd, concat_rev
        
        for s in ["+", "-"]:
            if in_exon[s]:
                all_predicted_exons.append((exon_start[s], contig_len-1, np.mean(exon_scores[s]), s))

        final_exons = post_process_exons(all_predicted_exons, contig_len=contig_len)
        with open(gff_path, 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            write_gff_header(writer, contig_name, contig_len)
            for s_p, e_p, s_v, str_v in final_exons:
                write_gff_entry(writer, contig_name, s_p, e_p, s_v, str_v)
        import gc; gc.collect(); torch.cuda.empty_cache()
    
    handle.remove()

if __name__ == "__main__":
    main()
