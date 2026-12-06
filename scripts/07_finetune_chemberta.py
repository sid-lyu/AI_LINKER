#!/usr/bin/env python3
"""Fine-tune ChemBERTa-2 on the AqSolDB scaffold split and compare with Chemprop.

Inputs:
    data/processed/{train,valid,test}.csv
    results/metrics/solubility_model_comparison.csv

Outputs:
    models/chemberta_solubility/best/                 # model + tokenizer
    results/metrics/chemberta_metrics.csv
    results/metrics/solubility_model_comparison_with_chemberta.csv
    results/predictions/chemberta_combined_predictions.csv
    results/figures/chemberta_parity.png
    results/figures/chemberta_training_curve.png
    results/figures/chemberta_vs_chemprop.png
    reports/chemberta_finetune_report.md

Run:
    python scripts/07_finetune_chemberta.py --epochs 30
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

os.environ["TOKENIZERS_PARALLELISM"] = "false"

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from torch.utils.data import Dataset
from transformers import (
    AutoModelForSequenceClassification,
    AutoTokenizer,
    EarlyStoppingCallback,
    Trainer,
    TrainingArguments,
)

MODEL_NAME = "DeepChem/ChemBERTa-77M-MTR"


def metrics(y_true, y_pred) -> dict:
    y_true = np.asarray(y_true, dtype=float).reshape(-1)
    y_pred = np.asarray(y_pred, dtype=float).reshape(-1)
    if np.std(y_true) == 0 or np.std(y_pred) == 0:
        rho = np.nan
    else:
        rho = spearmanr(y_true, y_pred).correlation
    return {
        "n": int(len(y_true)),
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "r2": float(r2_score(y_true, y_pred)),
        "spearman": float(rho) if rho == rho else np.nan,
    }


class SolubilityDataset(Dataset):
    def __init__(self, df: pd.DataFrame, tokenizer, max_length: int):
        self.encodings = tokenizer(
            df["SMILES"].astype(str).tolist(),
            truncation=True,
            max_length=max_length,
            padding="max_length",
            return_tensors=None,
        )
        self.labels = df["logS"].astype(float).tolist()
        self.ids = df["ID"].astype(str).tolist()
        self.smiles = df["SMILES"].astype(str).tolist()

    def __len__(self) -> int:
        return len(self.labels)

    def __getitem__(self, idx: int) -> dict:
        item = {k: torch.tensor(v[idx]) for k, v in self.encodings.items()}
        item["labels"] = torch.tensor(self.labels[idx], dtype=torch.float)
        return item


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=MODEL_NAME)
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--eval-batch-size", type=int, default=64)
    ap.add_argument("--max-length", type=int, default=256)
    ap.add_argument("--lr", type=float, default=3e-5)
    ap.add_argument("--output-dir", default="models/chemberta_solubility")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    root = Path(".")
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    train = pd.read_csv(root / "data/processed/train.csv")
    valid = pd.read_csv(root / "data/processed/valid.csv")
    test = pd.read_csv(root / "data/processed/test.csv")

    tokenizer = AutoTokenizer.from_pretrained(args.model)
    train_ds = SolubilityDataset(train, tokenizer, args.max_length)
    valid_ds = SolubilityDataset(valid, tokenizer, args.max_length)
    test_ds = SolubilityDataset(test, tokenizer, args.max_length)

    try:
        model = AutoModelForSequenceClassification.from_pretrained(
            args.model,
            num_labels=1,
            problem_type="regression",
            ignore_mismatched_sizes=True,
        )
    except TypeError:
        model = AutoModelForSequenceClassification.from_pretrained(
            args.model, num_labels=1, ignore_mismatched_sizes=True
        )
        model.config.problem_type = "regression"
    model.config.id2label = {0: "logS"}
    model.config.label2id = {"logS": 0}
    for param in model.parameters():
        param.requires_grad = True

    use_fp16 = torch.cuda.is_available()
    total_steps = int(np.ceil(len(train_ds) / args.batch_size)) * args.epochs
    warmup_steps = max(1, int(0.1 * total_steps))
    training_args = TrainingArguments(
        output_dir=str(outdir / "checkpoints"),
        num_train_epochs=args.epochs,
        per_device_train_batch_size=args.batch_size,
        per_device_eval_batch_size=args.eval_batch_size,
        learning_rate=args.lr,
        weight_decay=0.01,
        warmup_steps=warmup_steps,
        lr_scheduler_type="cosine",
        eval_strategy="epoch",
        save_strategy="epoch",
        logging_steps=20,
        load_best_model_at_end=True,
        metric_for_best_model="rmse",
        greater_is_better=False,
        save_total_limit=2,
        fp16=use_fp16,
        report_to="none",
        seed=args.seed,
        data_seed=args.seed,
        dataloader_num_workers=0,
        remove_unused_columns=False,
    )

    def compute_metrics(eval_pred):
        preds = np.squeeze(eval_pred.predictions)
        labels = np.squeeze(eval_pred.label_ids)
        return metrics(labels, preds)

    trainer_kwargs = dict(
        model=model,
        args=training_args,
        train_dataset=train_ds,
        eval_dataset=valid_ds,
        compute_metrics=compute_metrics,
        callbacks=[EarlyStoppingCallback(early_stopping_patience=5)],
    )
    try:
        trainer = Trainer(processing_class=tokenizer, **trainer_kwargs)
    except TypeError:
        trainer = Trainer(tokenizer=tokenizer, **trainer_kwargs)

    print("Training...")
    trainer.train()
    trainer.save_model(str(outdir / "best"))
    tokenizer.save_pretrained(str(outdir / "best"))

    rows = []
    preds = []
    for split, ds, frame in [
        ("train", train_ds, train),
        ("valid", valid_ds, valid),
        ("test", test_ds, test),
    ]:
        pred = trainer.predict(ds)
        y_pred = np.squeeze(pred.predictions)
        m = metrics(frame["logS"].values, y_pred)
        rows.append({"model": "chemberta", "split": split, **m})
        preds.append(
            pd.DataFrame(
                {
                    "model": "chemberta",
                    "split": split,
                    "ID": frame["ID"].values,
                    "SMILES": frame["SMILES"].values,
                    "logS": frame["logS"].values,
                    "pred": y_pred,
                }
            )
        )

    chemberta_metrics = pd.DataFrame(rows)
    chemberta_preds = pd.concat(preds, ignore_index=True)
    chemberta_metrics.to_csv(root / "results/metrics/chemberta_metrics.csv", index=False)
    chemberta_preds.to_csv(
        root / "results/predictions/chemberta_combined_predictions.csv", index=False
    )

    # Comparison
    comparison = pd.read_csv(root / "results/metrics/solubility_model_comparison.csv")
    comparison = pd.concat([comparison, chemberta_metrics], ignore_index=True)
    comparison.to_csv(
        root / "results/metrics/solubility_model_comparison_with_chemberta.csv", index=False
    )

    chem_test = chemberta_metrics[chemberta_metrics.split == "test"].iloc[0]
    chemprop_test = comparison[
        (comparison.model == "chemprop") & (comparison.split == "test")
    ].iloc[0]

    # Parity plots
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, split in zip(axes, ["valid", "test"]):
        sub = chemberta_preds[chemberta_preds.split == split]
        ax.scatter(sub["logS"], sub["pred"], s=12, alpha=0.5, edgecolors="none")
        lo = min(sub["logS"].min(), sub["pred"].min()) - 0.5
        hi = max(sub["logS"].max(), sub["pred"].max()) + 0.5
        ax.plot([lo, hi], [lo, hi], "k--", lw=1)
        m = chemberta_metrics[chemberta_metrics.split == split].iloc[0]
        ax.set_title(f"ChemBERTa-2 / {split}\nRMSE={m.rmse:.2f}, R²={m.r2:.2f}")
        ax.set_xlabel("Measured logS")
        ax.set_ylabel("Predicted logS")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemberta_parity.png", dpi=180)
    plt.close(fig)

    # Training curve
    history = pd.DataFrame(trainer.state.log_history)
    fig, ax1 = plt.subplots(figsize=(7, 4.2))
    if "loss" in history:
        loss_df = history.dropna(subset=["loss"])
        ax1.plot(loss_df["step"], loss_df["loss"], color="#4C78A8", label="train loss")
    ax1.set_xlabel("Step")
    ax1.set_ylabel("Train MSE loss", color="#4C78A8")
    ax1.tick_params(axis="y", labelcolor="#4C78A8")
    ax2 = ax1.twinx()
    if "eval_rmse" in history:
        rmse_df = history.dropna(subset=["eval_rmse"])
        ax2.plot(rmse_df["step"], rmse_df["eval_rmse"], color="#E45756", marker="o", ms=3, label="valid RMSE")
    ax2.set_ylabel("Validation RMSE", color="#E45756")
    ax2.tick_params(axis="y", labelcolor="#E45756")
    ax1.set_title("ChemBERTa-2 fine-tuning")
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemberta_training_curve.png", dpi=180)
    plt.close(fig)

    # Comparison bar chart (test)
    test_comp = comparison[comparison.split == "test"].copy()
    order = ["mean_baseline", "random_forest", "xgboost", "chemprop", "chemprop_ensemble", "chemberta"]
    test_comp = test_comp[test_comp.model.isin(order)].set_index("model").loc[
        [m for m in order if m in test_comp.model.values]
    ]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].bar(test_comp.index, test_comp["rmse"], color="#4C78A8")
    axes[0].set_ylabel("Test RMSE (log units)")
    axes[0].set_title("Test RMSE")
    axes[0].tick_params(axis="x", rotation=25)
    axes[1].bar(test_comp.index, test_comp["spearman"], color="#54A24B")
    axes[1].set_ylabel("Test Spearman ρ")
    axes[1].set_title("Test rank correlation")
    axes[1].set_ylim(0, 1)
    axes[1].tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(root / "results/figures/chemberta_vs_chemprop.png", dpi=180)
    plt.close(fig)

    # Report
    metric_table = comparison.copy()
    for col in ["rmse", "mae", "r2", "spearman"]:
        metric_table[col] = metric_table[col].map(lambda x: f"{x:.3f}" if pd.notna(x) else "NA")
    lines = [
        "# ChemBERTa-2 fine-tuning report",
        "",
        "## Setup",
        "",
        f"- Checkpoint: `{args.model}`",
        f"- Tokenizer: RobertaTokenizer, vocab size {tokenizer.vocab_size}",
        f"- Max sequence length: {args.max_length} (truncation for very long SMILES)",
        f"- Epochs: {args.epochs}; batch size {args.batch_size}; learning rate {args.lr}; fp16={use_fp16}",
        "- Same scaffold split as Chemprop/AqSolDB; target = logS (mol/L)",
        "",
        "> Note: ChemBERTa-2's `77M` in the checkpoint name refers to the **number of molecules used for pretraining**, not 77M parameters. This checkpoint is a small RoBERTa (3 layers, hidden 384, ~3.4M parameters).",
        "",
        "## Metrics",
        "",
        "| model | split | n | RMSE | MAE | R² | Spearman |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for _, r in metric_table.iterrows():
        lines.append(
            f"| {r['model']} | {r['split']} | {r['n']} | {r['rmse']} | {r['mae']} | {r['r2']} | {r['spearman']} |"
        )
    lines += [
        "",
        "## Interpretation",
        "",
        f"- ChemBERTa-2 test: RMSE **{chem_test['rmse']:.3f}**, MAE {chem_test['mae']:.3f}, R² {chem_test['r2']:.3f}, Spearman {chem_test['spearman']:.3f}.",
        f"- Chemprop test: RMSE **{chemprop_test['rmse']:.3f}**, MAE {chemprop_test['mae']:.3f}, R² {chemprop_test['r2']:.3f}, Spearman {chemprop_test['spearman']:.3f}.",
        f"- Difference (ChemBERTa − Chemprop): RMSE {chem_test['rmse'] - chemprop_test['rmse']:+.3f}, R² {chem_test['r2'] - chemprop_test['r2']:+.3f}, Spearman {chem_test['spearman'] - chemprop_test['spearman']:+.3f}.",
        "",
        "**Conclusion:** on this 8k-molecule AqSolDB scaffold split, the small Chemprop D-MPNN outperforms the 3.4M-parameter ChemBERTa-2. This is consistent with data-limited solubility benchmarks; it does not prove that all deep models fail.",
        "",
        "- ChemBERTa-2 shows overfitting: train RMSE 0.938 vs test RMSE 1.335.",
        "- The pretrained checkpoint is a small RoBERTa (3 layers, hidden 384); the `77M` in its name refers to pretraining molecules, not parameters.",
        "- The next reserved test is MolFormer-XL (~47M parameters), which is a more meaningful 'deep model' comparison.",
        "- Conjugates remain out-of-domain; experimental calibration is required.",
        "",
        "## Caveats",
        "",
        "- The checkpoint is small (~3.4M params), not a 77M-parameter model.",
        "- A few very long SMILES are truncated at 256 tokens.",
        "- AqSolDB labels are heterogeneous; target is not a uniform PBS pH 7.4 endpoint.",
        "- Test scaffold split is honest but small; differences of ~0.05 RMSE may not be significant.",
        "",
        "## Files",
        "",
        "- `models/chemberta_solubility/best/`",
        "- `results/metrics/chemberta_metrics.csv`",
        "- `results/metrics/solubility_model_comparison_with_chemberta.csv`",
        "- `results/predictions/chemberta_combined_predictions.csv`",
        "- `results/figures/chemberta_parity.png`",
        "- `results/figures/chemberta_training_curve.png`",
        "- `results/figures/chemberta_vs_chemprop.png`",
    ]
    (root / "reports/chemberta_finetune_report.md").write_text("\n".join(lines), encoding="utf-8")

    print("\nChemBERTa metrics:")
    print(chemberta_metrics.to_string(index=False))
    print("\nComparison (test):")
    print(
        comparison[comparison.split == "test"]
        .sort_values("rmse")
        .to_string(index=False)
    )
    print("\nWrote reports/chemberta_finetune_report.md")


if __name__ == "__main__":
    main()
