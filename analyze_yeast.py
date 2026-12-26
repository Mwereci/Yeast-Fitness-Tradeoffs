"""Shared imputation, rank correlation and clustering routines."""
import platform
import sys
from collections import Counter
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd


def knn_fill(values):
    """Apply documented impute.knn rules to conditions by strain."""
    data = values.T.copy()
    complete = data.copy()
    column_means = np.nanmean(data, axis=0)
    dense = np.isnan(data).mean(axis=1) <= .5
    candidates = data[dense]
    dense_index = np.flatnonzero(dense)
    for condition, target in enumerate(data):
        missing = np.isnan(target)
        if not missing.any():
            continue
        if not dense[condition]:
            complete[condition, missing] = column_means[missing]
            continue
        deltas = (candidates[:, ~missing] - target[~missing]) ** 2
        count = np.sum(~np.isnan(deltas), axis=1)
        distance = np.divide(np.nansum(deltas, axis=1), count,
                             out=np.full(len(count), np.inf), where=count > 0)
        distance[dense_index == condition] = np.inf
        nearest = np.argsort(distance, kind='stable')[:10]
        neighbors = candidates[nearest][:, missing]
        count = np.sum(~np.isnan(neighbors), axis=0)
        complete[condition, missing] = np.divide(
            np.nansum(neighbors, axis=0), count, out=column_means[missing].copy(), where=count > 0)
    assert np.isfinite(complete).all()
    assert np.array_equal(complete[~np.isnan(data)], data[~np.isnan(data)])
    return complete.T


def spearman(values):
    ranks = pd.DataFrame(values).rank(method='average').to_numpy()
    result = np.corrcoef(ranks, rowvar=False)
    assert np.isfinite(result).all()
    assert np.allclose(result, result.T)
    return result


def average_linkage(correlation):
    size = len(correlation)
    distances = 1 - correlation.copy()
    distances[np.tril_indices(size)] = np.inf
    weights = np.ones(size, dtype=int)
    node_labels = np.arange(size)
    tree = []
    for step in range(size - 1):
        a, b = np.unravel_index(np.argmin(distances), distances.shape)
        tree.append((int(node_labels[a]), int(node_labels[b]), distances[a, b]))
        active = np.flatnonzero(weights > 0)
        active = active[(active != a) & (active != b)]
        da = distances[np.minimum(a, active), np.maximum(a, active)]
        db = distances[np.minimum(b, active), np.maximum(b, active)]
        d = (weights[a] * da + weights[b] * db) / (weights[a] + weights[b])
        distances[np.minimum(a, active), np.maximum(a, active)] = d
        distances[b, :] = np.inf
        distances[:, b] = np.inf
        weights[a] += weights[b]
        weights[b] = 0
        node_labels[a] = size + step
    return tree


def cut(tree, group_numbers):
    size = len(tree) + 1
    labels = np.arange(size)
    clusterings = {}
    for step, (a, b, _) in enumerate(tree, start=1):
        labels[(labels == a) | (labels == b)] = size + step - 1
        if size - step in group_numbers:
            _, factors = np.unique(labels, return_inverse=True)
            clusterings[size - step] = factors + 1
    return clusterings


