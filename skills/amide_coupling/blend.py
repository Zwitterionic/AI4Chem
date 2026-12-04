"""Combine substrate-level yield estimates and within-pair condition effects."""

import numpy as np


def combine_yields(retrieved, profile, level_weight, condition_weight):
    retrieved = np.asarray(retrieved, dtype=float)
    profile = np.asarray(profile, dtype=float)
    gpt_level, profile_level = np.median(retrieved), np.median(profile)
    level = (1 - level_weight) * gpt_level + level_weight * profile_level
    effect = (1 - condition_weight) * (retrieved - gpt_level) + condition_weight * (profile - profile_level)
    return np.clip(level + effect, 0, 100)
