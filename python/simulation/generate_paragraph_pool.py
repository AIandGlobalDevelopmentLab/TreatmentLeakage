"""Step 2 of the simulation: the pool of GPT-2 paragraphs.

Each paragraph continues a prompt about one country. The prompt and a shift of the
next-word distribution towards eight topic keywords depend on the paragraph's
topic: treatment (T = 0 or 1), unobserved confounder (Cp = 0 or 1) or residual (R).
The prompts, keywords and shifts are in generation-config.yaml. Every paragraph is
stored with a tag that records its topic, value and prompt:

    <prompt source="T" value="1">The International Monetary Fund ... </prompt> generated text

Two sets are written, in the layout regenerate_texts.py reads:
    <out>/<i>.txt                   pool documents: paragraphs on T, Cp and R topics
    <out>/T_wrongorder/<i>_T.txt    separate treatment texts (topic T_separate)

IMPORTANT. This script is a seeded re-implementation of the generator class in the
original Jupyter notebook. The pool behind the published results was generated in
2021 without a random seed and was not archived, so it cannot be regenerated word
for word; a pool from this script is a new draw from the same generator. The
notebook patched a private method of an old version of the transformers library;
here the same shift is applied through the public LogitsProcessor interface, in
the same position (after the repeated-n-gram filter, before nucleus sampling).

    python generate_paragraph_pool.py --out generated
    python generate_paragraph_pool.py --out pool_small --n-docs 112 --n-tsep-docs 56 --design balanced
"""
import argparse
import os
import random
import re
import time

import numpy as np
import torch
import yaml
from transformers import GPT2LMHeadModel, GPT2Tokenizer, LogitsProcessor, LogitsProcessorList

from generate_structured_data import generate_instances

whitespace_re = re.compile('\\s+')


class KeywordShiftLogitsProcessor(LogitsProcessor):
    """Adds the topic's keyword shift to the next-token log-probabilities.

    As in the original notebook, the log-probability of the token that was just
    generated is also lowered by 24, which prevents immediate repetitions.
    """

    def __init__(self, offsets: torch.FloatTensor):
        self.offsets = offsets

    def __call__(self, input_ids: torch.Tensor, scores: torch.Tensor) -> torch.Tensor:
        batch_size, voc_size = scores.shape
        last = input_ids[:, -1]
        scores = (scores.t() - scores.logsumexp(dim=1)).t()
        scores = scores + self.offsets
        r = torch.arange(batch_size)
        scores[r, last] -= 24
        scores = (scores.t() - scores.logsumexp(dim=1)).t()
        return scores


class TextGenerator:
    def __init__(self, spec, tokenizer, model, batch_size):
        self.countries = spec['fillers']['SUBJECT']
        self.choices = list(spec['variables'].keys())
        self.probs = [item['text_prob'] for item in spec['variables'].values()]
        self.values = {choice: spec['variables'][choice]['values'] for choice in self.choices}
        self.subject_re = re.compile('\\*SUBJECT\\*')
        self.tokenizer = tokenizer
        self.model = model
        self.batch_size = batch_size

    def make_prompt(self, country, choice, value):
        prompt = random.choice(self.values[choice][value]['prompts'])
        return self.subject_re.sub(country, prompt)

    def plan_document(self, country, variables, n_units, choice=None):
        """The (topic, value, prompt) of each paragraph of one document."""
        units = []
        for _ in range(n_units):
            c = choice if choice else random.choices(self.choices, self.probs)[0]
            units.append((c, variables[c], self.make_prompt(country, c, variables[c])))
        return units

    def make_input_tensor(self, prompts):
        # Prompts are left-padded with the beginning-of-text token and, as in the
        # original notebook, the padding is not masked.
        tokenized = [self.tokenizer.encode(prompt) for prompt in prompts]
        max_len = max(len(ts) for ts in tokenized)
        for i in range(len(tokenized)):
            tokenized[i] = (max_len - len(tokenized[i])) * [self.tokenizer.bos_token_id] + tokenized[i]
        return torch.as_tensor(tokenized, device=self.model.device)

    def generate(self, units):
        """Generates one paragraph per (topic, value, prompt); returns the tagged texts."""
        groups = {}
        for i, (choice, value, prompt) in enumerate(units):
            groups.setdefault((choice, value), []).append((i, prompt))

        texts = [None] * len(units)
        for (choice, value), members in groups.items():
            value_spec = self.values[choice][value]
            keywords = value_spec.get('keywords')
            keyword_shift = value_spec.get('keyword_shift')

            voc_shift = torch.zeros(self.tokenizer.vocab_size, device=self.model.device)
            if keywords and keyword_shift:
                for wordpiece in set(self.tokenizer.encode(keywords)):
                    voc_shift[wordpiece] += keyword_shift

            for start in range(0, len(members), self.batch_size):
                chunk = members[start:start + self.batch_size]
                input_tensor = self.make_input_tensor([p for _, p in chunk])
                out_tensor = self.model.generate(
                    input_tensor,
                    attention_mask=torch.ones_like(input_tensor),
                    do_sample=True,
                    max_length=128,
                    top_k=50,   # the notebook left top_k at the library default of the time
                    top_p=0.95,
                    no_repeat_ngram_size=2,
                    num_return_sequences=1,
                    logits_processor=LogitsProcessorList([KeywordShiftLogitsProcessor(voc_shift)]),
                    pad_token_id=self.tokenizer.eos_token_id,
                )
                decoded = [self.tokenizer.decode(ts, skip_special_tokens=True) for ts in out_tensor]
                for (i, prompt), full in zip(chunk, decoded):
                    text = whitespace_re.sub(' ', full[len(prompt):].strip()).strip()
                    texts[i] = f'<prompt source="{choice}" value="{value}">{prompt}</prompt> ' + text
        return texts


def document_plan(n_docs, countries, design):
    """Country, T and Cp of each pool document.

    random:   country drawn at random; (Cp, T) drawn from the simulation's data-generating process.
    balanced: countries and the four (T, Cp) combinations are cycled, so that even a
              small pool holds paragraphs for every country and value.
    """
    if design == 'balanced':
        combos = [(0, 0), (1, 1), (1, 0), (0, 1)]   # (T, Cp); T alternates first
        return [(countries[i % len(countries)],) + combos[(i // len(countries)) % 4] for i in range(n_docs)]
    X = generate_instances(n_docs)
    cp, t = X[:, 3].astype(int), X[:, 4].astype(int)
    return [(random.choice(countries), int(t[i]), int(cp[i])) for i in range(n_docs)]


def write_documents(gen, plans, n_units, choice, filename, docs_per_call):
    t0 = time.time()
    for start in range(0, len(plans), docs_per_call):
        block = plans[start:start + docs_per_call]
        units, owner = [], []
        for d, (country, t, cp) in enumerate(block):
            variables = {'T': t, 'Cp': cp, 'R': 1, 'T_separate': t}
            doc_units = gen.plan_document(country, variables, n_units, choice)
            units.extend(doc_units)
            owner.extend([d] * len(doc_units))
        texts = gen.generate(units)
        for d in range(len(block)):
            with open(filename(start + d + 1), 'w', encoding='utf-8') as f:
                for o, text in zip(owner, texts):
                    if o == d:
                        print(text, '\n', file=f)
        done = start + len(block)
        print(f'  {done}/{len(plans)} documents, {time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default='generated', help='output folder of the pool')
    ap.add_argument('--config', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'generation-config.yaml'))
    ap.add_argument('--n-docs', type=int, default=6333, help='pool documents (the original pool had 6,333)')
    ap.add_argument('--paras-per-doc', type=int, default=20, help='paragraphs per pool document')
    ap.add_argument('--n-tsep-docs', type=int, default=9536, help='separate treatment texts (the original pool had 9,536)')
    ap.add_argument('--tsep-paras-per-doc', type=int, default=5, help='paragraphs per separate treatment text')
    ap.add_argument('--design', choices=['random', 'balanced'], default='random', help='see document_plan')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    ap.add_argument('--batch-size', type=int, default=256, help='paragraphs per call of the language model')
    ap.add_argument('--docs-per-call', type=int, default=64, help='documents generated together')
    args = ap.parse_args()

    random.seed(args.seed)
    np.random.seed(args.seed)
    torch.manual_seed(args.seed)

    with open(args.config, encoding='utf-8') as f:
        spec = yaml.safe_load(f)

    tokenizer = GPT2Tokenizer.from_pretrained('gpt2')
    model = GPT2LMHeadModel.from_pretrained('gpt2', pad_token_id=tokenizer.eos_token_id).to(args.device).eval()
    gen = TextGenerator(spec, tokenizer, model, args.batch_size)

    os.makedirs(f'{args.out}/T_wrongorder', exist_ok=True)

    print(f'Pool documents ({args.n_docs} x {args.paras_per_doc} paragraphs)')
    plans = document_plan(args.n_docs, gen.countries, args.design)
    # the T_separate topic has text_prob 0 in the configuration, so pool documents hold T, Cp and R paragraphs
    write_documents(gen, plans, args.paras_per_doc, None,
                    lambda i: f'{args.out}/{i}.txt', args.docs_per_call)

    print(f'Separate treatment texts ({args.n_tsep_docs} x {args.tsep_paras_per_doc} paragraphs)')
    plans = document_plan(args.n_tsep_docs, gen.countries, args.design)
    write_documents(gen, plans, args.tsep_paras_per_doc, 'T_separate',
                    lambda i: f'{args.out}/T_wrongorder/{i}_T.txt', args.docs_per_call)
